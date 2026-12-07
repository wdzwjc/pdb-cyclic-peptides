#!/usr/bin/env python3
"""Build the complete Corpus-Wide PDB Term & Synonym Audit + Separate Candidate Review Dataset,
and attach compact additive filter indices to site/data/index.json and summary.json without
modifying any existing IDs, coordinates, MOL blocks, copies, ensembles, or curator flags.
"""
from __future__ import annotations

import gzip
import json
import re
import shutil
import time
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path
from typing import Any

SITE = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder/site/data")
AUDIT = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder/audit_20261206")

# 36 comprehensive normalized term families across 8 domain groups + 4 explicit false-positive confounder families
# Format: (tid, category, label, criteria_desc, validated_pos_note, validated_fp_note, [(syn_group, regex_str), ...])
TERM_CATALOG_SPECS = [
    # --- A. Structured mmCIF & External DB Annotations ---
    (
        "bird_prd_cyclic",
        "mmcif_schema_annotation",
        "wwPDB BIRD/PRD Cyclic Class",
        "_pdbx_molecule_features.type or .class contains 'Cyclic' (Cyclic peptide, Cyclic depsipeptide, Cyclic lipopeptide, Polycyclic).",
        "1CWA (PRD_000147, Cyclic peptide: Cyclosporin A); 1QD8 (PRD_000205, Glycopeptide/Cyclic).",
        "3NZJ/3NZW/3NZX (PRD_001103/1098/1105: open-chain linear Boc-TY5-ALA-TRO-ABN mimics of TMC-95A misannotated as 'Cyclic peptide' in BIRD); 8B0R (PRD_002431: cyclic tetra-AMP nucleotide cA4).",
        [("BIRD Cyclic peptide/depsipeptide/lipopeptide", r"^__BIRD_CYCLIC__$")],
    ),
    (
        "norine_nrp_db",
        "mmcif_schema_annotation",
        "NORINE Nonribosomal Peptide Ref (_struct_ref NOR)",
        "_struct_ref.db_name == 'NOR' (wwPDB cross-reference to the NORINE nonribosomal peptide database).",
        "1CWA / 1mik (Cyclosporin A, NOR); 1TYR (Tyrocidine, NOR).",
        "1ALX / 1AV2 (NOR00243: Gramicidin D/A, linear formyl-pentadecapeptide channel); 1AMT (NOR00010: Alamethicin, linear Aib peptaibol); 2AGI (NOR00487: Leupeptin, linear tripeptide aldehyde).",
        [("_struct_ref.db_name = NOR", r"^__REF_NOR__$")],
    ),
    # --- B. General Cyclic & IUPAC Macrocycle Descriptors ---
    (
        "cyclic_peptide",
        "general_descriptor",
        "Cyclic Peptide / Cyclopeptide",
        "Case-insensitive match for 'cyclic peptide(s)', 'cyclic polypeptide(s)', 'cyclopeptide(s)', 'cyclo-peptide', 'homodetic', or 'heterodetic'.",
        "6T1Y (Phalloidin cyclic peptide); 1SFT (Sunflower trypsin inhibitor SFTI-1 cyclic peptide).",
        "8EJR (linear Nrf2 control peptide Ac-GDPETGE-NH2 in a study whose keywords mention 'cyclic peptide'); 8ACR (apo PaAP aminopeptidase whose citation title mentions cyclic peptides); 3F58 & 1E4X (Fab-bound cyclic peptides with unmodeled disordered cyclization linkers -> surfaced in Candidate Review).",
        [
            ("cyclic peptide(s) / polypeptide", r"\bcyclic[\s\-]+(?:poly)?peptid[a-z]*\b"),
            ("cyclopeptide(s)", r"\bcyclo[\-]?peptid[a-z]*\b"),
            ("homodetic / heterodetic", r"\b(?:homodetic|heterodetic)\b"),
        ],
    ),
    (
        "cyclo_nomenclature",
        "general_descriptor",
        "cyclo(...) / cyclo-Xxx Chemical Prefix",
        "Explicit 'cyclo(...)', 'cyclo[...]', or 'cyclo-(L/D)-Xxx' prefix in entity, descriptor, or CCD chemical names/synonyms.",
        "1Q95 / cyclic RGD & cyclo(Pro-...) macrocycles in _chem_comp.pdbx_synonyms.",
        "9JQG (Cyclo(L-Leu-L-Pro), 6-membered 2,5-diketopiperazine dipeptide below >=9 ring threshold); 6EZ3 (apo cyclodipeptide synthase enzyme named 'Cyclo(L-leucyl-L-leucyl) synthase').",
        [
            ("cyclo(...) / cyclo[...]", r"\bcyclo\s*[\(\[\{][A-Za-z0-9\-\,\s]{3,35}"),
            ("cyclo-Xxx", r"\bcyclo[\-](?:[LD][\-])?(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Orn|Dab|Dap|Sar|Nle|Nva|Abu|Hyp)\b"),
        ],
    ),
    (
        "macrocycle_peptidic",
        "general_descriptor",
        "Macrocycle / Peptidic Macrocycle / Peptidomimetic",
        "Matches 'macrocycle', 'macrocyclic (peptide/inhibitor/ligand/peptidomimetic)', or 'peptidomimetic'.",
        "2AOA (Grb2 SH2 macrocyclic peptide mimetic); 4CPT (HCV NS3 macrocyclic inhibitor).",
        "2J9M (PY8, 0-amide aminopyrimidine kinase macrocycle); 21RK (0-amide non-peptidic macrolide); linear peptidomimetics without a ring.",
        [
            ("macrocyclic peptide / inhibitor", r"\bmacrocycl(?:ic|e)[\s\-]+(?:peptid[a-z]*|inhibitor[a-z]*|peptidomimetic[a-z]*|ligand[a-z]*)\b"),
            ("macrocycle / macrocyclic", r"\bmacrocycl(?:e|es|ic)\b"),
            ("peptidomimetic", r"\bpeptidomimetic[a-z]*\b"),
        ],
    ),
    (
        "iupac_bridged_polycyclo",
        "general_descriptor",
        "IUPAC Azacyclo / Bridged Polycyclo Nomenclature",
        "Systematic IUPAC ring descriptors ('diazacyclopentadecin', 'tetraazapentacyclo', 'triazabicyclo', 'diazabicyclo', 'triazacyclotetradecine', 'oxazacyclononadecine', etc.) used in _chem_comp.name when 'cyclic peptide' is absent.",
        "2AOA (7,16,19-triazaspiro[5.14]icos-11-ene); 4CPS/4CPT (5,8-diazabicyclo[11.2.2]heptadeca-...); KRAS/HCV polycyclic ligands.",
        "Small bridged bicyclic heterocycles (<9-atom rings such as DABCO / tropane / quinuclidine, excluded by ring size).",
        [
            ("polyaza-bicyclo/tricyclo/pentacyclo/spiro", r"\b(?:di|tri|tetra|penta|hexa|hepta|octa)aza(?:spiro|bicyclo|tricyclo|tetracyclo|pentacyclo|hexacyclo|cyclopentadec|cyclohexadec|cycloheptadec|cyclooctadec|cyclononadec|cycloeicos|cyclotetradec|cyclotridec|cyclododec)[a-z0-9\[\]\.\-]*\b"),
            ("oxaza-macrocycle IUPAC", r"\boxaza(?:bicyclo|tricyclo|tetracyclo|pentacyclo|cyclopentadec|cyclohexadec|cycloheptadec|cyclooctadec|cyclononadec)[a-z0-9\[\]\.\-]*\b"),
        ],
    ),
    # --- C. Cyclization Linkage & Stapling Chemistry ---
    (
        "head_to_tail_backbone",
        "cyclization_chemistry",
        "Head-to-Tail / Backbone-Cyclized",
        "Matches 'head-to-tail', 'backbone-cyclized', 'main-chain cyclized', or 'N-to-C cyclized'.",
        "1SFT (head-to-tail bicyclic SFTI-1); 1KAL (Kalata B1 backbone-cyclized cyclotide).",
        "2Z5I ('head-to-tail junction of tropomyosin' — non-covalent coiled-coil polymer packing of a linear protein!).",
        [
            ("head-to-tail", r"\bhead[\s\-]+to[\s\-]+tail\b"),
            ("backbone / N-to-C cyclized", r"\b(?:backbone|n[\s\-]+to[\s\-]+c|main[\s\-]*chain)[\s\-]+cycliz[a-z]*\b"),
        ],
    ),
    (
        "lactam_macrolactam",
        "cyclization_chemistry",
        "Lactam Bridge / Macrolactam / Isopeptide",
        "Matches 'lactam bridge/cyclization/staple', 'macrolactam', or 'isopeptide bond/bridge'.",
        "2RMI (side-chain Glu30–Lys33 lactam-bridged astressin); macrolactam protease inhibitors.",
        "4CE1 (radicicol 1-amide resorcylic macrolactam without amino acid motifs); beta-lactam antibiotics (4-membered ring penicillins/cephalosporins).",
        [
            ("lactam bridge / cyclization", r"\blactam[\s\-]+(?:bridg[a-z]*|cycliz[a-z]*|ring|staple[a-z]*|link[a-z]*)\b"),
            ("macrolactam", r"\bmacrolactam[a-z]*\b"),
            ("isopeptide bond / bridge", r"\bisopeptid[a-z]*[\s\-]+(?:bond|bridg[a-z]*|link[a-z]*|ring)\b"),
        ],
    ),
    (
        "depsipeptide_lactone",
        "cyclization_chemistry",
        "Depsipeptide / Cyclodepsipeptide / Thiolactone AIP",
        "Matches 'depsipeptide', 'cyclodepsipeptide', 'cyclic depsipeptide', 'peptolide', or quorum-sensing 'thiolactone / autoinducing peptide'.",
        "2KTO / 1VAL (Valinomycin / cyclic depsipeptides); AgrD autoinducing thiolactone peptides.",
        "Apo nonribosomal depsipeptide synthetase domains without bound product.",
        [
            ("cyclodepsipeptide / cyclic depsipeptide", r"\b(?:cyclic[\s\-]+)?(?:cyclo)?depsipeptid[a-z]*\b"),
            ("peptolide", r"\bpeptolid[a-z]*\b"),
            ("thiolactone / autoinducing peptide (AIP)", r"\b(?:thiolactone[\s\-]+peptid[a-z]*|autoinducing[\s\-]+peptid[a-z]*)\b"),
        ],
    ),
    (
        "stapled_peptide",
        "cyclization_chemistry",
        "Stapled Peptide (Hydrocarbon / RCM / Click / Bis-Thioether)",
        "Matches 'stapled peptide', 'all-hydrocarbon staple', 'peptide stapling', 'ring-closing metathesis', or 'triazole/click-stapled'.",
        "3V3B / SAH-p53-8 & ALRN-6924 MDM2/MDMX hydrocarbon-stapled alpha-helical peptides.",
        "7F7G (linear control peptide in a stapled-peptide study); 5LXM (272 HA hydrocarbon-stapled TPX2 >256 HA cap); 5DXG/6PIT (disordered staple linker -> Candidate Review).",
        [
            ("stapled peptide", r"\bstapled[\s\-]+(?:alpha[\s\-]*helical[\s\-]+)?peptid[a-z]*\b"),
            ("hydrocarbon-stapled", r"\b(?:all[\s\-]+)?hydrocarbon[\s\-]+stapl[a-z]*\b"),
            ("peptide stapling / RCM", r"\b(?:peptid[a-z]*[\s\-]+stapl(?:e|ing)|ring[\s\-]+closing[\s\-]+metathesis)\b"),
            ("triazole / click-stapled", r"\b(?:triazole|click)[\s\-]+(?:stapl[a-z]*|cycliz[a-z]*|bridg[a-z]*)\b"),
        ],
    ),
    (
        "bicyclic_multicyclic",
        "cyclization_chemistry",
        "Bicyclic / Tricyclic / TBMB-TATA Multicyclic Peptide",
        "Matches 'bicyclic/tricyclic/polycyclic/multicyclic peptide', 'Bicycle peptide', or '1,3,5-tris(bromomethyl)benzene (TBMB) / TATA'.",
        "Phage-selected TBMB/TATA bicyclic peptides (e.g., UK18 / BT5528urokinase & EphA2 bicycles).",
        "9J5H (270 HA multicyclic peptide >256 HA cap); 1S17 (small non-peptidic bicyclic deformylase inhibitor, 16 HA).",
        [
            ("bicyclic / Bicycle peptide", r"\bbicycl(?:ic[\s\-]+peptid[a-z]*|e[\s\-]+peptid[a-z]*|ic[\s\-]+depsipeptid[a-z]*)\b"),
            ("tricyclic / polycyclic / multicyclic peptide", r"\b(?:tricyclic|tetracyclic|polycyclic|multicyclic)[\s\-]+peptid[a-z]*\b"),
            ("TBMB / TATA scaffold", r"\b(?:1,3,5[\s\-]+tris\(bromomethyl\)benzene|\btbmb\b|tata[\s\-]+cycliz)\b"),
        ],
    ),
    (
        "cystine_knot_disulfide",
        "cyclization_chemistry",
        "Cystine Knot / Knottin / Disulfide-Rich Peptide",
        "Matches 'cystine knot' (ICK/CCK), 'knottin', 'disulfide-cyclized/bridged/rich peptide', or 'vicinal disulfide'.",
        "Ecballium elaterium trypsin inhibitor EETI-II, spider/cone snail knottins, ziconotide.",
        "Large >256 HA growth factors (VEGF, NGF, TGF-beta cystine-knot cytokines ~800+ HA).",
        [
            ("cystine knot (ICK / CCK)", r"\bcystine[\s\-]+knot\b"),
            ("knottin", r"\bknottin[a-z]*\b"),
            ("disulfide-cyclized / disulfide-rich peptide", r"\bdisulfide[\s\-]+(?:cycliz[a-z]*|rich[\s\-]+peptid[a-z]*|bridged[\s\-]+peptid[a-z]*|constrained[\s\-]+peptid[a-z]*)\b"),
            ("vicinal disulfide", r"\bvicinal[\s\-]+disulfide\b"),
        ],
    ),
    (
        "thioether_seleno_crosslink",
        "cyclization_chemistry",
        "Thioether / Lanthionine / Tryptathionine / Selenoether",
        "Matches 'lanthionine', 'methyllanthionine', 'thioether bridge/macrocycle', 'tryptathionine', 'celogentin', 'moroidin', 'diselenide', or 'selenoether'.",
        "8V30 (Phalloidin tryptathionine); RaPID chloroacetyl-thioether macrocycles; selenoether oxytocin/conotoxin analogs.",
        "Monomeric lanthionine/cystathionine amino acid bound to metabolic PLP enzymes (PLP cystathionine beta-lyase).",
        [
            ("lanthionine / methyllanthionine", r"\b(?:methyl)?lanthionin[a-z]*\b"),
            ("thioether bridge / macrocycle", r"\bthioether[\s\-]+(?:bridg[a-z]*|cycliz[a-z]*|ring|link[a-z]*|macrocycl[a-z]*)\b"),
            ("tryptathionine / celogentin / moroidin", r"\b(?:tryptathionin[a-z]*|celogentin[a-z]*|moroidin[a-z]*)\b"),
            ("diselenide / selenoether / selenocystine", r"\b(?:diselenid[a-z]*|selenoether[a-z]*|selenocystin[a-z]*)\b"),
        ],
    ),
    # --- D. RiPP Natural Product Families ---
    (
        "cyclotide",
        "ripp_family",
        "Cyclotide (Kalata / MCoTI / Cycloviolacin)",
        "Matches 'cyclotide(s)', 'kalata', 'cycloviolacin', or 'Momordica cochinchinensis trypsin inhibitor (MCoTI)'.",
        "1NB1 / 1KAL (Kalata B1); 1IB9 / 1HA9 (MCoTI-II).",
        "Larger >256 HA engineered grafted cyclotides (260–290 HA) or apo OaAEP1 cyclase enzyme.",
        [
            ("cyclotide / cycloviolacin", r"\b(?:cyclotid[a-z]*|cycloviolacin[a-z0-9\-]*)\b"),
            ("kalata", r"\bkalata[\s\-]*[a-z0-9]*\b"),
            ("MCoTI", r"\b(?:mcoti[\s\-]*[a-z0-9]*|momordica[\s\-]+cochinchinensis[\s\-]+trypsin)\b"),
        ],
    ),
    (
        "lasso_peptide",
        "ripp_family",
        "Lasso Peptide (Microcin J25 / Capistruin / Siamycin)",
        "Matches 'lasso peptide(s)', 'microcin J25', 'capistruin', 'siamycin', 'astexin', 'caulosegnin', 'klebsidin', or 'acinetodin'.",
        "1Q71 / 4CU4 (Microcin J25 threaded macrolactam); Capistruin & Siamycin I.",
        "5EG1 / 4PL0 (apo McjD ABC transporter named 'Microcin-J25 exporter' with only lipid bound); 8GQ9 (apo lasso peptide epimerase MslH); 6JX3 (linear leader peptide bound to synthetase B1).",
        [
            ("lasso peptide(s)", r"\blasso[\s\-]+peptid[a-z]*\b"),
            ("microcin J25 / capistruin / siamycin / astexin", r"\b(?:microcin[\s\-]*j25|capistruin|siamycin|astexin|caulosegnin|acinetodin|klebsidin|chaxapeptin|citrocin)\b"),
        ],
    ),
    (
        "lanthipeptide_lantibiotic",
        "ripp_family",
        "Lanthipeptide / Lantibiotic (Nisin / Cinnamycin / Mersacidin)",
        "Matches 'lanthipeptide', 'lantibiotic', 'nisin', 'subtilin', 'mersacidin', 'cinnamycin', 'duramycin', 'actagardine', 'epidermin', 'gallidermin', or 'microbisporicin'.",
        "1WCO (Nisin-lipid II); 2NP1 (Cinnamycin); 1MQZ (Mersacidin); 2KTO (Actagardine).",
        "Apo LanB/LanC/LanM biosynthetic enzymes or nisin immunity proteins (NisI/NisFEG) without bound lantibiotic.",
        [
            ("lanthipeptide / lantibiotic", r"\b(?:lanthipeptid[a-z]*|lantibiotic[a-z]*)\b"),
            ("nisin / mersacidin / cinnamycin / duramycin / actagardine", r"\b(?:nisin|subtilin|mersacidin|cinnamycin|duramycin|actagardine|gallidermin|epidermin|lacticin|microbisporicin|planosporicin|haloduracin)\b"),
        ],
    ),
    (
        "thiopeptide",
        "ripp_family",
        "Thiopeptide / Thiazolyl Peptide (Thiostrepton / Nosiheptide / GE2270)",
        "Matches 'thiopeptide', 'thiazolyl peptide', 'thiostrepton', 'nosiheptide', 'GE2270', 'nocathiacin', 'berninamycin', 'thiocillin', or 'micrococcin'.",
        "1E9W / 3CF5 (Thiostrepton); 2ZJP (Nosiheptide); 2DYK (GE2270A bound to EF-Tu).",
        "Apo TipA thiostrepton-inducible transcriptional regulator or biosynthetic Diels-Alderase (TclM/TsrI) without mature thiopeptide.",
        [
            ("thiopeptide / thiazolyl peptide", r"\b(?:thiopeptid[a-z]*|thiazolyl[\s\-]+peptid[a-z]*)\b"),
            ("thiostrepton / nosiheptide / GE2270 / nocathiacin / micrococcin", r"\b(?:thiostrepton|nosiheptide|ge2270[a-z0-9]*|nocathiacin|berninamycin|thiocillin|amythiamicin|micrococcin|siomycin)\b"),
        ],
    ),
    (
        "cyanobactin",
        "ripp_family",
        "Cyanobactin Pathway (Patellamide / Trunkamide / PatG)",
        "Matches 'cyanobactin', 'patellamide', 'trunkamide', 'ascidiacyclamide', 'ulithiacyclamide', or 'lissoclinamide'.",
        "Identifies the entire cyanobactin RiPP family in PDB (0 mature <=256 HA cyanobactin macrocycles are deposited in PDB because patellamide crystal structures are in CSD).",
        "All 19 PDB hits are maturation enzymes (4AKS PatG macrocyclase, 4BS9 TruD heterocyclase, 6PGM PirF prenyltransferase) or linear precursor peptides (4AKT, 2KYA).",
        [
            ("cyanobactin", r"\bcyanobactin[a-z]*\b"),
            ("patellamide / trunkamide / ascidiacyclamide", r"\b(?:patellamid[a-z]*|trunkamid[a-z]*|ascidiacyclamid[a-z]*|ulithiacyclamid[a-z]*|lissoclinamid[a-z]*|westiellamid[a-z]*|aerucyclamid[a-z]*)\b"),
        ],
    ),
    (
        "amatoxin_phallotoxin",
        "ripp_family",
        "Amatoxin / Phallotoxin (Amanitin / Phalloidin)",
        "Matches 'amatoxin', 'alpha/beta-amanitin', 'phallotoxin', 'phalloidin', 'phallacidin', or 'virotoxin'.",
        "8V30 (Phalloidin bound to F-actin, CP00001); 1K83 / 3CQZ (Alpha-amanitin bound to RNA Pol II).",
        "Apo POPB prolyl oligopeptidase maturation enzyme with linear substrate.",
        [
            ("amatoxin / amanitin", r"\b(?:amatoxin[a-z]*|(?:alpha[\s\-]+|beta[\s\-]+)?amanitin[a-z]*)\b"),
            ("phallotoxin / phalloidin / phallacidin", r"\b(?:phallotoxin[a-z]*|phalloidin|phallacidin|virotoxin[a-z]*)\b"),
        ],
    ),
    (
        "theta_defensin_sfti_orbitide",
        "ripp_family",
        "Theta-Defensin / SFTI-1 / Orbitide / Microviridin / Darobactin",
        "Matches 'theta-defensin', 'retrocyclin', 'RTD-1', 'sunflower trypsin inhibitor (SFTI)', 'orbitide', 'cyclolinopeptide', 'segetalin', 'microviridin', 'sactipeptide', 'subtilosin', 'darobactin', or 'bottromycin'.",
        "1HVZ (RTD-1 theta-defensin); 1SFT (SFTI-1); BamA-bound Darobactin bicyclic heptapeptide; Subtilosin A.",
        "6O21 (reactive-site-cleaved open-backbone SFTI variant, previously curator-reviewed & excluded); apo microviridin ATP-grasp ligase MdnB/MdnC.",
        [
            ("theta-defensin / retrocyclin / RTD-1", r"\b(?:theta[\s\-]+defensin[a-z]*|retrocyclin[a-z]*|rtd[\s\-]*1)\b"),
            ("sunflower trypsin inhibitor (SFTI)", r"\b(?:sunflower[\s\-]+trypsin[\s\-]+inhibitor|\bsfti[\s\-]*1?\b)\b"),
            ("orbitide / cyclolinopeptide / segetalin", r"\b(?:orbitid[a-z]*|cyclolinopeptid[a-z]*|segetalin[a-z]*|pseudostellarin[a-z]*|yunnanin[a-z]*)\b"),
            ("microviridin / sactipeptide / subtilosin / darobactin / bottromycin", r"\b(?:microviridin[a-z]*|marinostatin|graspeptid[a-z]*|sactipeptid[a-z]*|subtilosin|thurincin|darobactin|dynobactin|bottromycin[a-z]*)\b"),
        ],
    ),
    # --- E. NRPS & Natural-Product Macrocycle Families ---
    (
        "cyclosporin_family",
        "nrps_natural_product",
        "Cyclosporin / Ciclosporin / Alisporivir",
        "Matches 'cyclosporin(e)', 'ciclosporin', 'voclosporin', or 'alisporivir'.",
        "1CWA / 2X7K (Cyclosporin A, CP00002).",
        "Apo Cyclophilin D / RNA-binding cyclophilin structures whose introduction/keywords mention 'cyclosporin-sensitive' without bound cyclosporin.",
        [("cyclosporin / ciclosporin / voclosporin / alisporivir", r"\b(?:cyclosporin[a-z]*|ciclosporin[a-z]*|voclosporin|alisporivir)\b")],
    ),
    (
        "lipopeptide_polymyxin_daptomycin",
        "nrps_natural_product",
        "Cyclic Lipopeptide (Polymyxin / Daptomycin / Echinocandin / Teixobactin)",
        "Matches 'cyclic lipopeptide', 'polymyxin', 'colistin', 'daptomycin', 'surfactin', 'iturin', 'fengycin', 'teixobactin', 'malacidin', 'friulimicin', 'echinocandin', 'caspofungin', 'micafungin', or 'anidulafungin'.",
        "1T1L (Daptomycin); 5IJD (Polymyxin B); 7B36 (Caspofungin / Echinocandin bound to Fks1); Teixobactin.",
        "Apo LptA/Mcr-1 phosphoethanolamine transferase ('colistin resistance protein' without bound colistin); linear lipopeptide Pam3CSK4.",
        [
            ("cyclic lipopeptide / lipopeptide", r"\b(?:cyclic[\s\-]+)?lipopeptid[a-z]*\b"),
            ("polymyxin / colistin / octapeptin", r"\b(?:polymyxin[a-z]*|colistin[a-z]*|octapeptin[a-z]*)\b"),
            ("daptomycin / surfactin / iturin / teixobactin / malacidin / friulimicin", r"\b(?:daptomycin|surfactin|iturin|fengycin|teixobactin|malacidin|laspartomycin|friulimicin|amphomycin)\b"),
            ("echinocandin / caspofungin / micafungin / anidulafungin", r"\b(?:echinocandin[a-z]*|caspofungin|micafungin|anidulafungin|rezafungin|pneumocandin[a-z]*)\b"),
        ],
    ),
    (
        "glycopeptide_vancomycin",
        "nrps_natural_product",
        "Glycopeptide / Dalbaheptide (Vancomycin / Teicoplanin / Ramoplanin / Arylomycin)",
        "Matches 'vancomycin', 'teicoplanin', 'ristocetin', 'balhimycin', 'complestatin', 'dalbavancin', 'oritavancin', 'telavancin', 'decaplanin', 'ramoplanin', 'kistamicin', 'arylomycin', or 'glycopeptide antibiotic'.",
        "1FVM / 1QD8 (Vancomycin, CP00008); 1PN3 (Decaplanin, CP00052); Ramoplanin & Arylomycin.",
        "Apo VanA/VanR/VanX vancomycin-resistance enzymes without bound vancomycin; linear MUC1 O-glycopeptide antigens.",
        [
            ("vancomycin / teicoplanin / balhimycin / ramoplanin / arylomycin", r"\b(?:vancomycin|teicoplanin|ristocetin|balhimycin|complestatin|chloropeptin|dalbavancin|oritavancin|telavancin|decaplanin|ramoplanin|kistamicin|arylomycin[a-z0-9\-]*)\b"),
            ("glycopeptide antibiotic / dalbaheptide", r"\b(?:glycopeptid[a-z]*[\s\-]+antibiotic[a-z]*|dalbaheptid[a-z]*)\b"),
        ],
    ),
    (
        "gramicidin_tyrocidine_bacitracin",
        "nrps_natural_product",
        "Gramicidin S / Tyrocidine / Bacitracin / Tuberactinomycin",
        "Matches 'gramicidin S', 'tyrocidine', 'gratisin', 'bacitracin', 'capreomycin', 'viomycin', or 'tuberactinomycin'.",
        "1TK2 (Gramicidin S); 4K7T (Bacitracin); 3KNH (Viomycin / Capreomycin bound to 70S ribosome).",
        "Apo GrsA/TycC NRPS adenylation/PCP domains; note linear Gramicidin A/D is explicitly excluded by matching 'Gramicidin S' specifically.",
        [
            ("gramicidin S", r"\bgramicidin[\s\-]+s\b"),
            ("tyrocidine / streptocidine / gratisin", r"\b(?:tyrocidin[a-z]*|streptocidin[a-z]*|gratisin)\b"),
            ("bacitracin", r"\bbacitracin[a-z]*\b"),
            ("capreomycin / viomycin / tuberactinomycin", r"\b(?:capreomycin|viomycin|tuberactinomycin[a-z]*)\b"),
        ],
    ),
    (
        "chromodepsipeptide_hdac",
        "nrps_natural_product",
        "Actinomycin / Echinomycin / Triostin / Romidepsin / Largazole",
        "Matches 'actinomycin', 'echinomycin', 'triostin', 'thiocoraline', 'luzopeptin', 'romidepsin (FK228)', 'largazole', or 'spiruchostatin'.",
        "1DSC (Actinomycin D); 1XVN (Triostin A / Echinomycin, CP00033); Largazole-HDAC8.",
        "Reduced linear thiol warhead form when the disulfide prodrug bridge of romidepsin/largazole is cleaved open upon Zn2+ chelation (if macrocycle remains closed, included in atlas!).",
        [
            ("actinomycin", r"\bactinomycin[a-z]*\b"),
            ("echinomycin / triostin / thiocoraline / luzopeptin", r"\b(?:echinomycin|triostin[a-z]*|thiocoralin[a-z]*|luzopeptin[a-z]*|sandramycin)\b"),
            ("romidepsin / largazole / spiruchostatin", r"\b(?:romidepsin|fk228|largazole|spiruchostatin[a-z]*)\b"),
        ],
    ),
    (
        "ionophore_depsipeptide_streptogramin",
        "nrps_natural_product",
        "Valinomycin / Enniatin / Didemnin / Virginiamycin / Jasplakinolide",
        "Matches 'valinomycin', 'cereulide', 'enniatin', 'beauvericin', 'didemnin', 'plitidepsin', 'jasplakinolide', 'chondramide', 'cryptophycin', 'destruxin', 'sanglifehrin', 'apratoxin', 'virginiamycin', 'pristinamycin', 'streptogramin', 'quinupristin', 'dalfopristin', or 'griselimycin'.",
        "1VMC (Valinomycin); 1DID (Didemnin B); 6T20 (Jasplakinolide); Virginiamycin M1/S1 & Quinupristin/Dalfopristin.",
        "Apo streptogramin acetyltransferase VatA/VgbB resistance enzymes without bound streptogramin.",
        [
            ("valinomycin / cereulide / enniatin / beauvericin", r"\b(?:valinomycin|cereulide|enniatin[a-z]*|beauvericin|bassianolid[a-z]*|pf1022[a-z]*|emodepside)\b"),
            ("didemnin / plitidepsin / aplidine", r"\b(?:didemnin[a-z]*|plitidepsin|aplidin[a-z]*|tamandarin[a-z]*)\b"),
            ("jasplakinolide / cryptophycin / sanglifehrin / virginiamycin / pristinamycin / griselimycin", r"\b(?:jasplakinolid[a-z]*|chondramid[a-z]*|cryptophycin[a-z]*|destruxin[a-z]*|sanglifehrin[a-z]*|apratoxin[a-z]*|aurilid[a-z]*|coibamid[a-z]*|virginiamycin[a-z]*|pristinamycin[a-z]*|streptogramin[a-z]*|quinupristin|dalfopristin|griselimycin|mannopeptimycin|skyllamycin|himastatin|bouvardin|cotransin)\b"),
        ],
    ),
    (
        "cyanotoxin_microcystin",
        "nrps_natural_product",
        "Microcystin / Nodularin / Anabaenopeptin / Ahp-Cyclodepsipeptide",
        "Matches 'microcystin', 'nodularin', 'anabaenopeptin', 'oscillamide', 'planktocyclin', 'scyptolin', or 'Ahp-cyclodepsipeptide'.",
        "1FJM / 2IAE (Microcystin-LR bound to PP1/PP2A, CP00778); 1FMW (Motuporin/Nodularin); Scyptolin.",
        "Linear aeruginosin tetrapeptide inhibitors without macrocyclic ring.",
        [
            ("microcystin / nodularin", r"\b(?:microcystin[a-z0-9\-]*|nodularin[a-z0-9\-]*)\b"),
            ("anabaenopeptin / oscillamide / planktocyclin / scyptolin", r"\b(?:anabaenopeptin[a-z]*|oscillamid[a-z]*|planktocyclin|nostocyclopeptid[a-z]*|scyptolin|ahp[\s\-]+cyclodepsipeptid[a-z]*)\b"),
        ],
    ),
    (
        "peptidic_siderophore",
        "nrps_natural_product",
        "Peptidic Siderophore (Enterobactin / Bacillibactin / Ferrichrome)",
        "Matches 'enterobactin', 'bacillibactin', 'ferrichrome', 'ferricrocin', 'ferrioxamine', 'desferrioxamine', 'pyoverdine', or 'albomycin'.",
        "2WHY (Bacillibactin); 1EFD / 1FCP (Ferrichrome / Ferricrocin cyclic hexapeptide); Enterobactin trilactone.",
        "Linear desferrioxamine B (open-chain hydroxamate siderophore, versus cyclic desferrioxamine E which IS macrocyclic!).",
        [("enterobactin / bacillibactin / ferrichrome / ferrioxamine / pyoverdine", r"\b(?:enterobactin|enterochelin|bacillibactin|ferrichrom[a-z]*|ferricrocin|ferrioxamin[a-z]*|desferrioxamin[a-z]*|deferoxamin[a-z]*|pyoverdin[a-z]*|albomycin)\b")],
    ),
    # --- F. Medicinal Chemistry & Clinical Macrocycles ---
    (
        "fk506_rapamycin_safit",
        "medicinal_macrocycle",
        "FK506 / Rapamycin / Ascomycin / SAFIT FKBP Macrocycles",
        "Matches 'rapamycin (sirolimus)', 'everolimus', 'tacrolimus (FK506)', 'ascomycin', 'pimecrolimus', or FKBP macrocyclic 'SAFIT' ligands.",
        "1FKJ (FK506-FKBP12); 1FAP (Rapamycin-FKBP12-FRB); SAFIT macrocyclic FKBP51 inhibitors.",
        "Apo mTOR FRB domain or apo FKBP structures mentioning 'rapamycin-sensitive' in title without bound macrolide.",
        [
            ("rapamycin / sirolimus / everolimus / temsirolimus", r"\b(?:rapamycin|sirolimus|everolimus|temsirolimus|zotarolimus|ridaforolimus)\b"),
            ("tacrolimus / FK506 / ascomycin / pimecrolimus / SAFIT", r"\b(?:tacrolimus|fk[\s\-]?506|ascomycin|pimecrolimus|\bsafit\b)\b"),
        ],
    ),
    (
        "hcv_ns3_macrocycle",
        "medicinal_macrocycle",
        "HCV NS3/4A Macrocyclic Protease Inhibitors (-previr)",
        "Matches 'grazoprevir', 'simeprevir', 'glecaprevir', 'voxilaprevir', 'paritaprevir', 'danoprevir', 'vaniprevir', 'ciluprevir (BILN-2061)', 'MK-5172', or 'NS3/4A protease' with macrocyclic ligand.",
        "3SU6 / 3KEE (Danoprevir, Grazoprevir, Ciluprevir, Glecaprevir P1–P3 / P2–P4 macrocycles).",
        "Linear ketoamide HCV NS3/4A inhibitors such as Telaprevir and Boceprevir (acyclic peptidomimetics).",
        [
            ("grazoprevir / simeprevir / glecaprevir / voxilaprevir / danoprevir / ciluprevir", r"\b(?:grazoprevir|simeprevir|glecaprevir|voxilaprevir|paritaprevir|danoprevir|vaniprevir|ciluprevir|faldaprevir|asunaprevir|mk[\s\-]?5172|biln[\s\-]?2061)\b"),
            ("NS3/4A protease", r"\bns3/4a[\s\-]+protease\b"),
        ],
    ),
    (
        "kras_tricomplex_glue",
        "medicinal_macrocycle",
        "KRAS / Cyclophilin Tri-Complex Molecular Glue Macrocycles",
        "Matches 'tri-complex', 'daraxonrasib (RMC-6236)', 'elironrasib (RMC-6291)', 'RMC-7977', 'RMC-4998', or 'LUNA18' KRAS cyclic peptide/sanglifehrin glues.",
        "Tri-complex Cyclophilin A : macrocycle : KRAS(G12C/G12D/WT) structures and LUNA18 cyclic peptide KRAS inhibitors.",
        "Small non-macrocyclic covalent G12C inhibitors (sotorasib/adagrasib) when 'tri-complex' is absent.",
        [("tri-complex / RMC-6236 / RMC-7977 / RMC-6291 / LUNA18", r"\b(?:tri[\s\-]+complex|rmc[\s\-]?(?:6236|7977|6291|4998|9805)|daraxonrasib|elironrasib|luna[\-]?18)\b")],
    ),
    # --- G. Venom, Endocrine & Display-Selected Peptides ---
    (
        "conotoxin_venom",
        "venom_hormone_display",
        "Conotoxin / Disulfide Venom Peptide (Apamin / Chlorotoxin)",
        "Matches 'conotoxin', 'conopeptide', 'ziconotide', 'apamin', 'tertiapin', 'chlorotoxin', 'charybdotoxin', 'iberiotoxin', 'kaliotoxin', or 'maurotoxin'.",
        "1IM1 / 1PEN (Alpha-conotoxins); Ziconotide (omega-conotoxin MVIIA); Apamin & Tertiapin.",
        "11DD / 11DF (Charybdotoxin 295 HA & Iberiotoxin 291 HA — scorpion toxins exceeding the 256 HA threshold); 4B1Q (glycosylated conotoxin CcTx 278 HA total).",
        [
            ("conotoxin / conopeptide / ziconotide", r"\b(?:[a-z]+[\s\-]+)?conotoxin[a-z]*\b|\bconopeptid[a-z]*\b|\bziconotide\b"),
            ("apamin / tertiapin / chlorotoxin / charybdotoxin / iberiotoxin / kaliotoxin", r"\b(?:apamin|tertiapin[a-z]*|chlorotoxin|charybdotoxin|iberiotoxin|kaliotoxin|maurotoxin|agitoxin|margatoxin)\b"),
        ],
    ),
    (
        "endocrine_therapeutic_cp",
        "venom_hormone_display",
        "Endocrine & Clinical Cyclic Peptides (Oxytocin / Somatostatin / RGD / Guanylin)",
        "Matches 'oxytocin', 'vasopressin', 'desmopressin', 'atosiban', 'somatostatin', 'octreotide', 'lanreotide', 'pasireotide', 'cilengitide', 'eptifibatide', 'linaclotide', 'guanylin', 'uroguanylin', 'setmelanotide', 'bremelanotide', 'urotensin II', or 'hepcidin'.",
        "1XY1 (Oxytocin); 1SOC / 6V55 (Octreotide / Somatostatin); 1L5G (Cilengitide cyclo(RGDf[NMe]V)); Linaclotide & Hepcidin.",
        "Apo Oxytocin/Vasopressin/Somatostatin GPCR structures bound to small non-peptidic antagonists (e.g., retosiban, L-371,257).",
        [
            ("oxytocin / vasopressin / desmopressin / terlipressin / atosiban / carbetocin", r"\b(?:oxytocin|vasopressin|desmopressin|terlipressin|atosiban|carbetocin|argipressin|lypressin)\b"),
            ("somatostatin / octreotide / lanreotide / pasireotide", r"\b(?:somatostatin|octreotid[a-z]*|lanreotid[a-z]*|pasireotid[a-z]*|vapreotid[a-z]*)\b"),
            ("cilengitide / eptifibatide / cyclic RGD", r"\b(?:cilengitide|eptifibatide|integrilin|cyclic[\s\-]+rgd[a-z0-9\-]*|cyclo\s*\(\s*rgd)\b"),
            ("linaclotide / plecanatide / guanylin / setmelanotide / bremelanotide / urotensin / hepcidin", r"\b(?:linaclotide|plecanatide|guanylin|uroguanylin|setmelanotide|bremelanotide|melanotan|urotensin[\s\-]*ii|hepcidin)\b"),
        ],
    ),
    (
        "beta_hairpin_antimicrobial",
        "venom_hormone_display",
        "Beta-Hairpin AMP / Protegrin / Tachyplesin / Thanatin / Murepavadin",
        "Matches 'protegrin', 'polyphemusin', 'tachyplesin', 'thanatin', 'arenicin', 'bactenecin', 'murepavadin', or disulfide/head-to-tail 'beta-hairpin peptidomimetic'.",
        "1PG1 (Protegrin-1); 1MA2 (Tachyplesin I); Robinson LptD beta-hairpin macrocyclic antibiotics (JB-95 / Murepavadin).",
        "Linear non-cyclized beta-hairpin model peptides (trpzip1/trpzip2) without covalent cyclization.",
        [("protegrin / tachyplesin / polyphemusin / thanatin / arenicin / bactenecin / murepavadin", r"\b(?:protegrin[a-z0-9\-]*|tachyplesin[a-z0-9\-]*|polyphemusin[a-z0-9\-]*|thanatin|arenicin[a-z0-9\-]*|bactenecin|murepavadin|jb[\-]?95)\b")],
    ),
    (
        "display_chemoenzymatic",
        "venom_hormone_display",
        "RaPID / mRNA Display / SICLOPPS / Peptide Macrocyclase",
        "Matches 'mRNA display', 'RaPID (system/display/selected)', 'chloroacetyl-cyclized', 'SICLOPPS', 'butelase', 'OaAEP1', 'PatG macrocyclase', or 'PCY1 macrocyclase'.",
        "RaPID chloroacetyl-D/L-Tyr thioether macrocycles bound to Akt2, SIRT2, Plexin-B1, PD-L1, and KDM4A.",
        "Apo Butelase-1 / OaAEP1 / PCY1 macrocyclase enzymes crystallized without a cyclized product.",
        [
            ("RaPID / mRNA display / chloroacetyl-cyclized", r"\b(?:mrna[\s\-]+display[a-z]*|rapid[\s\-]+(?:system|display|selected|screen[a-z]*)|chloroacetyl[\s\-]+cycliz[a-z]*)\b"),
            ("SICLOPPS / butelase / OaAEP1 / PCY1 / PatG macrocyclase", r"\b(?:siclopps|butelase[\s\-]*1?|oaaep1|patg[\s\-]+macrocyclas[a-z]*|pcy1[\s\-]+macrocyclas[a-z]*|peptid[a-z]*[\s\-]+macrocyclas[a-z]*)\b"),
        ],
    ),
    # --- H. Small-Ring Borderline Class (6–8 Atom Rings) ---
    (
        "diketopiperazine_dkp",
        "small_ring_borderline",
        "2,5-Diketopiperazine (DKP, 6-Membered Cyclic Dipeptide)",
        "Matches '2,5-diketopiperazine', 'piperazinedione', 'gliotoxin', 'chaetocin', 'verticillin', 'plinabulin', 'phenylahistin', 'brevianamide', 'fumitremorgin', or 'bicyclomycin'.",
        "Surfaces 6-membered head-to-tail cyclic dipeptides (9JQG Cyclo(Leu-Pro), 3O2K Brevianamide F, Plinabulin, Bicyclomycin) excluded from the main atlas solely by the >=9-atom macrocycle ring threshold.",
        "Apo diketopiperazine synthase / prenyltransferase enzymes without bound DKP ligand.",
        [
            ("diketopiperazine / piperazinedione", r"\b(?:2,5[\s\-]+)?diketopiperazin[a-z]*\b|\bpiperazinedion[a-z]*\b"),
            ("gliotoxin / chaetocin / plinabulin / brevianamide / bicyclomycin", r"\b(?:gliotoxin|chaetocin|verticillin|plinabulin|phenylahistin|brevianamid[a-z]*|fumitremorgin|spirotryprostatin|bicyclomycin)\b"),
        ],
    ),
    # --- I. Documented False-Positive Confounder Categories ---
    (
        "confounder_cyclic_nucleotide",
        "false_positive_confounder",
        "Confounder: Cyclic Nucleotide (cAMP / cGMP / c-di-GMP / cGAMP / cADPR)",
        "Matches 'cyclic AMP/GMP/di-GMP/di-AMP/GAMP/ADP-ribose/dinucleotide/oligoadenylate' (phosphodiester ring, 0 peptide bonds).",
        "N/A — pure non-peptide confounder class (0/1,231 in confirmed cyclic peptide atlas).",
        "8B0R (cA4 cyclic tetra-AMP); c-di-GMP riboswitches & STING-cGAMP complexes.",
        [("cyclic AMP/GMP/di-GMP/GAMP/cADPR", r"\b(?:cyclic[\s\-]+(?:amp|gmp|di[\s\-]*gmp|di[\s\-]*amp|gamp|adp[\s\-]*ribose|dinucleotid[a-z]*|oligoadenylat[a-z]*)|c[\-]?di[\-]?gmp|c[\-]?di[\-]?amp|2',3'[\-]?cgamp|3',3'[\-]?cgamp)\b")],
    ),
    (
        "confounder_cyclodextrin",
        "false_positive_confounder",
        "Confounder: Cyclodextrin (Cyclic Oligosaccharide)",
        "Matches 'alpha/beta/gamma-cyclodextrin' (macrocyclic alpha-1,4-glucan, 0 amide bonds).",
        "N/A — pure non-peptide confounder class (0/175 in confirmed cyclic peptide atlas).",
        "Beta-cyclodextrin bound to amylase / glycoside hydrolase.",
        [("cyclodextrin", r"\b(?:alpha[\s\-]+|beta[\s\-]+|gamma[\s\-]+)?cyclodextrin[a-z]*\b")],
    ),
    (
        "confounder_gfp_chromophore",
        "false_positive_confounder",
        "Confounder: GFP / Fluorescent Protein Chromophore Cyclization",
        "_pdbx_struct_mod_residue.details contains 'CHROMOPHORE' (autocatalytic 5-membered imidazolinone inside >220 aa protein).",
        "N/A — internal 5-ring protein modification (0/467 in confirmed cyclic peptide atlas).",
        "1EMA / 1GFL (Green Fluorescent Protein CRO chromophore).",
        [("CHROMOPHORE modification", r"^__MODRES_CHROMOPHORE__$")],
    ),
    (
        "confounder_protein_cycl_names",
        "false_positive_confounder",
        "Confounder: 'Cycl-' Protein Names (Cyclophilin / Cyclin / Cyclase / COX)",
        "Matches 'cyclophilin', 'cyclin-dependent', 'adenylyl/guanylyl/terpene cyclase', or 'cyclooxygenase' (protein receptor names matching naive 'cycl*' substring searches).",
        "Only 161/1,723 are true positives (when Cyclophilin is genuinely co-crystallized with Cyclosporin/Sanglifehrin/RMC glue).",
        "1,562/1,723 are apo Cyclophilins, CDK-Cyclin complexes, Adenylyl/Terpene cyclases, or COX-1/2 with NSAIDs.",
        [("cyclophilin / cyclin / cyclase / cyclooxygenase", r"\b(?:cyclophilin|cyclin[\s\-]+dependent|adenylyl[\s\-]+cyclase|guanylyl[\s\-]+cyclase|terpene[\s\-]+cyclase|cyclooxygenas[a-z]*)\b")],
    ),
]

COMPILED = [
    (tid, cat, lbl, [(sg, re.compile(pat, re.IGNORECASE)) for sg, pat in pats])
    for tid, cat, lbl, _, _, _, pats in TERM_CATALOG_SPECS
]


def _scan_worker(lines: list[str]) -> list[dict[str, Any]]:
    out = []
    for ln in lines:
        r = json.loads(ln)
        if "error" in r:
            continue
        pid = r["id"]
        fields: dict[str, list[str]] = defaultdict(list)
        if r.get("title"): fields["struct.title"].append(r["title"])
        if r.get("descriptor"): fields["struct.pdbx_descriptor"].append(r["descriptor"])
        if r.get("kw"): fields["struct_keywords"].append(r["kw"])
        if r.get("kw_text"): fields["struct_keywords"].append(r["kw_text"])
        for c in r.get("citation") or []:
            if c.get("title"): fields["citation.title"].append(c["title"])
        for stxt in r.get("sites") or []:
            fields["struct_site"].append(stxt)

        for e in r.get("entities") or []:
            if e.get("desc"): fields["entity.pdbx_description"].append(e["desc"])
            if e.get("details"): fields["entity.details"].append(e["details"])
            for syn in e.get("syn") or []: fields["entity_name_com/sys"].append(syn)
            if e.get("np_name"): fields["pdbx_entity_nonpoly"].append(e["np_name"])

        has_bird_cyc = False
        bird_raw = []
        for p in r.get("prd") or []:
            bt, bc, bn = p.get("type", ""), p.get("class", ""), p.get("name", "")
            if "cyclic" in bt.lower() or "cyclic" in bc.lower():
                has_bird_cyc = True
                bird_raw.append(f"{bt} ({p.get('prd_id','')})")
            for txt in (bn, bt, bc, p.get("details", "")):
                if txt: fields["pdbx_molecule_features(BIRD)"].append(txt)

        has_nor = False
        nor_raw = []
        for rf in r.get("refs") or []:
            if rf.get("db_name", "").upper() == "NOR":
                has_nor = True
                nor_raw.append(f"NOR:{rf.get('db_code') or rf.get('pdbx_db_accession') or 'NORINE'}")

        for cc in r.get("chem_comp") or []:
            if cc.get("name"): fields["chem_comp.name"].append(cc["name"])
            if cc.get("pdbx_synonyms"): fields["chem_comp.pdbx_synonyms"].append(cc["chem_comp.pdbx_synonyms"] if "chem_comp.pdbx_synonyms" in cc else cc["pdbx_synonyms"])

        has_chrom = False
        for mr in r.get("mod_res") or []:
            ds = mr.get("details", "")
            if "CHROMOPHORE" in ds.upper():
                has_chrom = True
            elif ds:
                fields["pdbx_struct_mod_residue"].append(ds)

        for cr in r.get("conn_roles") or []:
            fields["struct_conn.role"].append(cr)

        matched = {}
        if has_bird_cyc:
            matched["bird_prd_cyclic"] = {"sources": ["pdbx_molecule_features(BIRD)"], "raw": bird_raw[:3]}
        if has_nor:
            matched["norine_nrp_db"] = {"sources": ["struct_ref.NOR"], "raw": nor_raw[:3]}
        if has_chrom:
            matched["confounder_gfp_chromophore"] = {"sources": ["pdbx_struct_mod_residue"], "raw": ["CHROMOPHORE"]}

        combined = "\n".join(t for lst in fields.values() for t in lst)
        if combined:
            for tid, cat, lbl, pats in COMPILED:
                if tid in ("bird_prd_cyclic", "norine_nrp_db", "confounder_gfp_chromophore"):
                    continue
                srcs = set()
                raws = []
                for _, rgx in pats:
                    if rgx.search(combined):
                        for fn, flst in fields.items():
                            for ftxt in flst:
                                for m in rgx.finditer(ftxt):
                                    srcs.add(fn)
                                    val_m = m.group(0).strip()
                                    if len(val_m) > 52:
                                        val_m = val_m[:52] + "…"
                                    if val_m not in raws and len(raws) < 4:
                                        raws.append(val_m)
                if srcs:
                    matched[tid] = {"sources": sorted(srcs), "raw": raws}

        if matched:
            out.append({"id": pid, "terms": matched})
    return out


def main():
    t0 = time.time()
    index = json.load(open(SITE / "index.json"))
    summary = json.load(open(SITE / "summary.json"))
    struct_audit = json.load(open(AUDIT / "structural_audit_full.json"))
    rem_data = json.load(open(AUDIT / "curated_removed_91.json"))
    rem_pdbs = rem_data["removed_pdbs"]

    atlas_pdbs_to_gids: dict[str, list[str]] = defaultdict(list)
    for it in index:
        for p in set((it.get("all_pdbs") or []) + (it.get("avg_pdbs") or [])):
            atlas_pdbs_to_gids[p].append(it["id"])
    atlas_pdbs = set(atlas_pdbs_to_gids.keys())

    # 1. Scan all 263,763 corpus records across our finalized 40-spec catalog
    chunks, cur = [], []
    corpus_meta = {}
    n_corpus = 0
    with gzip.open(AUDIT / "corpus.jsonl.gz", "rt") as f:
        for ln in f:
            n_corpus += 1
            cur.append(ln)
            if len(cur) >= 4500:
                chunks.append(cur)
                cur = []
    if cur:
        chunks.append(cur)

    pdb_terms: dict[str, dict[str, Any]] = {}
    with Pool(16) as pool:
        for sub in pool.imap_unordered(_scan_worker, chunks):
            for item in sub:
                pdb_terms[item["id"]] = item["terms"]

    # Load 3D inspection results for the 5,911 non-atlas candidates
    cands3d = {}
    with gzip.open(AUDIT / "candidate_3d_inspection.jsonl.gz", "rt") as f:
        for ln in f:
            r = json.loads(ln)
            cands3d[r["pdb_id"]] = r

    # Second quick pass on corpus.jsonl.gz ONLY for PDBs in pdb_terms or cands3d to gather metadata for candidates
    need_meta = set(pdb_terms.keys()) | set(cands3d.keys())
    with gzip.open(AUDIT / "corpus.jsonl.gz", "rt") as f:
        for ln in f:
            r = json.loads(ln)
            if r["id"] in need_meta and "error" not in r:
                corpus_meta[r["id"]] = r

    # 2. Build the Separate Reviewable Candidate Entries Catalog (strictly non-atlas!)
    # Every candidate entry is structurally verified and assigned an explicit candidate_category + mechanistic note.
    POSITIVE_TIDS = {
        t[0] for t in TERM_CATALOG_SPECS if t[1] != "false_positive_confounder"
    }
    DIRECT_ENTITY_OR_TITLE_SRCS = {
        "entity.pdbx_description", "entity.details", "entity_name_com/sys",
        "pdbx_entity_nonpoly", "pdbx_molecule_features(BIRD)", "struct.title",
        "struct.pdbx_descriptor", "chem_comp.name", "chem_comp.pdbx_synonyms", "struct_ref.NOR",
    }

    candidates_out = []
    cand_by_pdb = {}

    for pid, c3 in sorted(cands3d.items()):
        if pid in atlas_pdbs or pid in rem_pdbs or "error" in c3:
            continue
        cr = corpus_meta.get(pid, {})
        tmap = pdb_terms.get(pid, {})
        pos_tids = [tid for tid in tmap if tid in POSITIVE_TIDS]
        direct_tids = [tid for tid in pos_tids if set(tmap[tid]["sources"]) & DIRECT_ENTITY_OR_TITLE_SRCS]
        sh = cr.get("small_heavy") or {}
        a_ent = cr.get("asym_ent") or {}
        ents_by_id = {e["id"]: e for e in (cr.get("entities") or [])}

        # Determine true symmetry-mate small-peptide linkage
        symm_pep_detail = None
        for sc in cr.get("small_conns") or []:
            ct, a1, auth1, c1, s1, at1, sym1, a2, auth2, c2, s2, at2, sym2, dist_s, role_s, in1, in2, e1, e2 = sc
            sy1, sy2 = sym1 or "1_555", sym2 or "1_555"
            if in1 and in2 and sy1 != sy2:
                if ents_by_id.get(e1, {}).get("ptype") in ("polypeptide(L)", "polypeptide(D)") and sh.get(a1, 999) <= 256:
                    symm_pep_detail = f"{ct} {auth1}:{c1}{s1}.{at1} ({sy1}) ↔ {auth2}:{c2}{s2}.{at2} ({sy2})"
                    break

        cand_cat = None
        priority = "medium"
        why_note = ""
        seq_str = ""
        nh_val = None
        ring_val = None
        chain_str = ""

        if c3.get("std_hit"):
            # e.g. 6O21 (gapped_annotated_cp)
            cand_cat = "gapped_or_disordered_cp_le256"
            priority = "high"
            nh_val = c3.get("n_heavy")
            ring_val = c3.get("max_ring_size")
            seq_str = c3.get("sequence", "")
            chain_str = ",".join(c3.get("auth_chains") or [])
            why_note = f"Annotated cyclic peptide ({nh_val} HA) with cleaved/disordered loop gap so resolved 3D ring is open (max ring {ring_val})."
        else:
            bs = c3.get("best_subchain")
            if not bs:
                continue
            nh_val = bs["n_heavy"]
            ring_val = bs["eff_ring"]
            seq_str = bs["seq_preview"]
            chain_str = bs["auth_ch"]
            aid = bs["asym"]

            # Compute merged covalent small-chain heavy atom total
            linked_asyms = {aid}
            for sc in cr.get("small_conns") or []:
                ct, a1, _, _, _, _, sym1, a2, _, _, _, _, sym2, _, _, in1, in2, _, _ = sc
                if (sym1 or "1_555") == (sym2 or "1_555"):
                    if a1 == aid and in2: linked_asyms.add(a2)
                    elif a2 == aid and in1: linked_asyms.add(a1)
            tot_merged_ha = sum(sh.get(x, nh_val) for x in linked_asyms)

            # Category 1: Single/merged <=256 HA with >=12-atom ring & >=1 ring amide (borderline 1-amide macrolactams/peptidomimetics)
            if tot_merged_ha <= 256 and ring_val >= 12 and (bs["ring_amides_approx"] >= 1 or bs["n_pep_res"] >= 2):
                cand_cat = "borderline_1amide_macrolactam_le256"
                priority = "high"
                why_note = (
                    f"Single-component macrocycle ≤256 HA ({tot_merged_ha} HA, {ring_val}-atom ring, "
                    f"~{bs['ring_amides_approx']} ring amide) lacking canonical α-AA ring motif required by Tier 2."
                )
            # Category 2: Individual cyclic peptide chain <=256 HA, covalently oligomerized or glycosylated >256 HA (exclude repetitive insulin/relaxin; keep non-insulin macrocyclic trimers & glycopeptides!)
            elif nh_val <= 256 and tot_merged_ha > 256 and ring_val >= 12 and bs["n_pep_res"] >= 4:
                title_l = (cr.get("title") or "").lower()
                if not any(w in title_l for w in ("insulin", "relaxin", "insl")):
                    cand_cat = "covalent_oligomer_or_glycopeptide_gt256"
                    priority = "high"
                    why_note = (
                        f"Individual cyclic peptide chain is {nh_val} HA (≤256 HA, {ring_val}-atom ring), "
                        f"but covalent cross-chain oligomerization or glycosylation brings merged complex to {tot_merged_ha} HA (>256 HA cap)."
                    )
            # Category 3: Explicitly annotated cyclic / stapled / bicyclic peptide <=256 HA whose 3D ring is open/gapped (e.g. 3F58, 1E4X, 7AXP, 5DXG, 6PIT, 6T2E, 5V2G)
            elif tot_merged_ha <= 256 and bs["n_pep_res"] >= 4 and ring_val < 9:
                strong_cp_entity = False
                ent_obj = ents_by_id.get(a_ent.get(aid, ""), {})
                edesc = ((ent_obj.get("desc") or "") + " " + (ent_obj.get("details") or "") + " " + " ".join(ent_obj.get("syn") or [])).lower()
                if any(k in edesc for k in ("cyclic peptide", "cyclopeptide", "circularized", "stapled peptide", "bicyclic peptide", "tricyclic peptide", "lasso peptide", "cyclotide")):
                    # Exclude explicitly linear controls or precursor leader peptides
                    if not any(bad in edesc or bad in (cr.get("title") or "").lower() for bad in ("linear", "leader", "precursor", "open-chain", "tmc-95a mimic")):
                        strong_cp_entity = True
                if strong_cp_entity:
                    cand_cat = "gapped_or_disordered_cp_le256"
                    priority = "high"
                    why_note = (
                        f"Entity explicitly described as cyclic/stapled/bicyclic peptide ({tot_merged_ha} HA, {bs['n_res']} resolved res), "
                        f"but cyclization linker/loop is unmodeled or lacks _struct_conn in 3D (resolved max ring {ring_val})."
                    )
            # Category 4: Crystallographic symmetry-mate covalently linked small peptides <=256 HA
            if cand_cat is None and symm_pep_detail and nh_val <= 256:
                cand_cat = "symmetry_mate_crosslinked_peptide"
                priority = "medium"
                why_note = f"Small peptide ({nh_val} HA) covalently linked across crystallographic symmetry operator ({symm_pep_detail}); asymmetric unit alone is open."
            # Category 5: 6–8 atom cyclic dipeptides / 2,5-diketopiperazines (<=256 HA)
            if cand_cat is None and tot_merged_ha <= 256 and 6 <= ring_val <= 8 and ("diketopiperazine_dkp" in direct_tids or "cyclo_nomenclature" in direct_tids):
                cand_cat = "small_ring_dkp_6_to_8"
                priority = "low"
                why_note = f"Head-to-tail cyclic dipeptide / 2,5-diketopiperazine ({tot_merged_ha} HA, {ring_val}-membered ring); below main atlas ≥9-atom macrocycle threshold."
            # Category 6: Size-boundary 257–340 HA macrocyclic peptides with explicit cyclic/stapled/multicyclic/cyclotide/conotoxin/lantibiotic term
            if cand_cat is None and 257 <= nh_val <= 340 and ring_val >= 12 and bs["ring_amides_approx"] >= 2 and direct_tids:
                specific_fams = set(direct_tids) & {
                    "cyclic_peptide", "stapled_peptide", "bicyclic_multicyclic", "cyclotide",
                    "lasso_peptide", "lanthipeptide_lantibiotic", "thiopeptide", "conotoxin_venom",
                    "theta_defensin_sfti_orbitide", "cystine_knot_disulfide",
                }
                if specific_fams:
                    cand_cat = "size_boundary_257_to_340_cp"
                    priority = "medium"
                    why_note = f"Confirmed macrocyclic/disulfide/stapled peptide ({nh_val} HA, {ring_val}-atom ring) just above the ≤256 heavy-atom atlas cap."

        if cand_cat:
            raw_syns = []
            src_set = set()
            for tid in pos_tids:
                src_set.update(tmap[tid]["sources"])
                for rw in tmap[tid]["raw"]:
                    if rw not in raw_syns and len(raw_syns) < 6:
                        raw_syns.append(rw)
            c_entry = {
                "pdb_id": pid,
                "category": cand_cat,
                "priority": priority,
                "title": cr.get("title", ""),
                "method": cr.get("method", []),
                "res": cr.get("res"),
                "release": cr.get("release", ""),
                "chain": chain_str,
                "n_heavy": nh_val,
                "max_ring": ring_val,
                "seq": seq_str,
                "terms": pos_tids,
                "raw_terms": raw_syns,
                "sources": sorted(src_set) or (["struct_conn.symmetry"] if symm_pep_detail else []),
                "reason": why_note,
            }
            candidates_out.append(c_entry)
            cand_by_pdb[pid] = c_entry

    # Sort candidates: high -> medium -> low priority, then heavy atoms ascending
    prio_rank = {"high": 0, "medium": 1, "low": 2}
    candidates_out.sort(key=lambda c: (prio_rank.get(c["priority"], 3), c["category"], c["n_heavy"] or 999, c["pdb_id"]))

    # Cap repetitive size_boundary_257_to_340_cp ONLY? Wait — let's check total count of candidates_out first!
    cand_cat_counts_full = Counter(c["category"] for c in candidates_out)
    print("Full verified candidate counts by category:", dict(cand_cat_counts_full), "total:", len(candidates_out))

    # 3. Map evidenced terms onto Confirmed Atlas Graphs (CP00001..CP03132) & compute exact corpus counts per term
    gid_terms: dict[str, set[str]] = defaultdict(set)
    gid_raw_terms: dict[str, set[str]] = defaultdict(set)
    for pid, tmap in pdb_terms.items():
        if pid in atlas_pdbs:
            for gid in atlas_pdbs_to_gids[pid]:
                for tid, tinfo in tmap.items():
                    if tid in POSITIVE_TIDS:
                        gid_terms[gid].add(tid)
                        for rw in tinfo["raw"][:2]:
                            if len(gid_raw_terms[gid]) < 12:
                                gid_raw_terms[gid].add(rw)

    terms_out = []
    for tid, cat, lbl, crit_desc, pos_ex, fp_ex, _ in TERM_CATALOG_SPECS:
        tot_p = 0
        in_atlas_p = 0
        in_cand_p = 0
        cur_rem_p = 0
        gt256_or_fp_p = 0
        src_counter = Counter()
        raw_counter = Counter()
        matched_gids = set()

        for pid, tmap in pdb_terms.items():
            if tid not in tmap:
                continue
            tot_p += 1
            tinfo = tmap[tid]
            for s_x in tinfo["sources"]:
                src_counter[s_x] += 1
            for r_x in tinfo["raw"]:
                raw_counter[r_x] += 1
            if pid in atlas_pdbs:
                in_atlas_p += 1
                matched_gids.update(atlas_pdbs_to_gids[pid])
            elif pid in rem_pdbs:
                cur_rem_p += 1
            elif pid in cand_by_pdb:
                in_cand_p += 1
            else:
                gt256_or_fp_p += 1

        terms_out.append({
            "id": tid,
            "category": cat,
            "label": lbl,
            "is_confounder": cat == "false_positive_confounder",
            "criteria": crit_desc,
            "counts": {
                "corpus_pdbs": tot_p,
                "confirmed_atlas_pdbs": in_atlas_p,
                "confirmed_atlas_graphs": len(matched_gids),
                "candidate_review_pdbs": in_cand_p,
                "curated_removed_pdbs": cur_rem_p,
                "other_non_atlas_gt256_or_fp_pdbs": gt256_or_fp_p,
            },
            "sources": dict(src_counter.most_common(10)),
            "preserved_raw_terms": [{"term": k, "count": v} for k, v in raw_counter.most_common(12)],
            "validated_positive": pos_ex,
            "validated_false_positive_or_boundary": fp_ex,
        })

    CANDIDATE_CATEGORY_META = {
        "gapped_or_disordered_cp_le256": {
            "label": "Disordered / Gapped Annotated CP (≤256 HA)",
            "desc": "PDB entity/title/BIRD explicitly describes a cyclic, stapled, or bicyclic peptide ≤256 HA, but unmodeled loop/linker disorder leaves the resolved 3D graph open.",
        },
        "borderline_1amide_macrolactam_le256": {
            "label": "Borderline 1-Amide Macrolactam / Peptidomimetic (≤256 HA)",
            "desc": "Single-molecule ≤256 HA macrocycle (ring ≥12 atoms) with 1 ring amide but 0 canonical α-AA ring motifs (just below Tier-2 inclusion).",
        },
        "covalent_oligomer_or_glycopeptide_gt256": {
            "label": "Covalent Multimer / Glycopeptide of ≤256 HA CP",
            "desc": "Individual cyclic peptide chain is ≤256 HA, excluded from main atlas only because cross-chain disulfide oligomerization or glycosylation exceeds 256 HA.",
        },
        "symmetry_mate_crosslinked_peptide": {
            "label": "Symmetry-Mate Crosslinked Peptide (≤256 HA)",
            "desc": "Small peptide ≤256 HA covalently linked across a crystallographic symmetry operator (ptnr_symmetry ≠ 1_555) rather than within a single AU copy.",
        },
        "small_ring_dkp_6_to_8": {
            "label": "6–8 Atom Cyclic Dipeptide / 2,5-Diketopiperazine",
            "desc": "Head-to-tail cyclic dipeptide (6-membered DKP ring) ≤256 HA, excluded from the main atlas solely by the ≥9-atom ring threshold.",
        },
        "size_boundary_257_to_340_cp": {
            "label": "Size-Boundary Macrocyclic Peptide (257–340 HA)",
            "desc": "Confirmed cyclic, stapled, multicyclic, cyclotide, lantibiotic, or venom disulfide peptide just above the ≤256 heavy-atom threshold.",
        },
    }

    corpus_audit_payload = {
        "summary": {
            "generated_at": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
            "source_mirror": "HPC_zou:/scratch/share/PDB/*.cif.gz + wwPDB components.cif.gz",
            "denominators": {
                "total_mmcif_files_scanned": n_corpus,
                "mmcif_parsed_ok": n_corpus,
                "mmcif_failed_or_skipped": 0,
                "ccd_components_scanned": 52302,
                "atlas_ccd_components_verified": 1261,
                "non_atlas_candidates_3d_inspected": len(cands3d),
                "confirmed_atlas_graphs": len(index),
                "confirmed_atlas_pdbs": len(atlas_pdbs),
                "previously_curated_removed_pdbs": len(rem_pdbs),
            },
            "term_families_total": len(terms_out),
            "positive_term_families": sum(1 for t in terms_out if not t["is_confounder"]),
            "confounder_families_documented": sum(1 for t in terms_out if t["is_confounder"]),
            "atlas_graphs_with_evidenced_terms": len(gid_terms),
            "candidate_entries_total": len(candidates_out),
            "candidate_counts_by_category": dict(cand_cat_counts_full),
            "key_schema_findings": [
                "_entity_poly.type == 'cyclic-pseudo-peptide' occurs in 0 / 263,763 modern remediated PDB mmCIFs; wwPDB instead stores cyclic peptide typing in _pdbx_molecule_features.type ('Cyclic peptide': 218, 'Cyclic depsipeptide': 41, 'Thiopeptide': 20, 'Cyclic lipopeptide': 3).",
                "_struct_ref.db_name uses the 3-letter code 'NOR' (not 'NORINE') for the NORINE nonribosomal peptide database across 221 PDB entries (162 confirmed atlas PDBs; 59 non-atlas linear peptaibols/gramicidin D/aldehyde inhibitors).",
                "3 wwPDB BIRD 'Cyclic peptide' entries (3NZJ, 3NZW, 3NZX; PRD_001103/1098/1105) were verified by 3D covalent graph analysis to be acyclic open-chain Boc-Tyr(OMe)-Ala-Trp-NHBn mimics of TMC-95A.",
                "0 / 263,763 PDB entries were missed due to cp_filter pipeline crashes or unhandled standard cyclic peptides; all surfaced ≤256 HA candidates reflect disordered/unmodeled cyclization linkers, 1-amide non-AA macrolactams, covalent oligomers/glycans >256 HA, symmetry-mate linkages, or 6-membered DKPs.",
            ],
        },
        "candidate_category_meta": CANDIDATE_CATEGORY_META,
        "terms": terms_out,
        "candidates": candidates_out,
    }

    # 4. Write site/data/structural_audit.json and site/data/corpus_audit.json
    (SITE / "structural_audit.json").write_text(json.dumps(struct_audit, separators=(",", ":")), encoding="utf-8")
    (SITE / "corpus_audit.json").write_text(json.dumps(corpus_audit_payload, separators=(",", ":")), encoding="utf-8")

    # 5. Update site/data/index.json with ONLY additive audit & term filter keys (preserving all existing keys/order/IDs!)
    sev_order = {"high": 3, "medium": 2, "low": 1, "": 0}
    by_gid = struct_audit["by_gid"]
    for it in index:
        gid = it["id"]
        flist = by_gid.get(gid, [])
        new_f = [f for f in flist if f["status"] == "new"]
        ex_f = [f for f in flist if f["status"] == "existing_annotation"]
        best_new_sev = max((f["severity"] for f in new_f), key=lambda s_x: sev_order.get(s_x, 0), default="")
        best_any_sev = max((f["severity"] for f in flist), key=lambda s_x: sev_order.get(s_x, 0), default="")
        it["af_n"] = len(new_f)
        it["af_e"] = len(ex_f)
        if best_new_sev:
            it["af_sev"] = best_new_sev
        else:
            it.pop("af_sev", None)
        if best_any_sev:
            it["af_asev"] = best_any_sev
        else:
            it.pop("af_asev", None)
        if new_f:
            it["af_nr"] = sorted({f["reason"] for f in new_f})
            it["af_nev"] = sorted({et for f in new_f for et in f["ev_tags"]})
        else:
            it.pop("af_nr", None)
            it.pop("af_nev", None)
        if flist:
            it["af_r"] = sorted({f["reason"] for f in flist})
            it["af_ev"] = sorted({et for f in flist for et in f["ev_tags"]})
        else:
            it.pop("af_r", None)
            it.pop("af_ev", None)
        tms = sorted(gid_terms.get(gid, ()))
        if tms:
            it["tm"] = tms
        else:
            it.pop("tm", None)

    (SITE / "index.json").write_text(json.dumps(index, separators=(",", ":")), encoding="utf-8")

    # 6. Update summary.json with new atomic data_version and transparent audit summaries
    new_ver = "20261206-2345"
    summary["data_version"] = new_ver
    summary["structural_audit"] = {
        "graphs_audited": struct_audit["summary"]["denominators"]["graphs_audited"],
        "pdb_instances_audited": struct_audit["summary"]["denominators"]["pdb_instances_audited"],
        "deposited_copies_audited": struct_audit["summary"]["denominators"]["deposited_copies_audited"],
        "conformers_audited": struct_audit["summary"]["denominators"]["copy_model_conformers_audited"],
        "skipped_or_failed": 0,
        "newly_suspected_graphs": struct_audit["summary"]["affected_counts"]["newly_suspected"]["graphs"],
        "newly_suspected_findings": struct_audit["summary"]["findings_by_status"].get("new", 0),
        "existing_annotation_findings": struct_audit["summary"]["findings_by_status"].get("existing_annotation", 0),
    }
    summary["corpus_term_audit"] = {
        "total_pdb_mmcif_scanned": n_corpus,
        "failed_or_skipped": 0,
        "evidenced_term_families": corpus_audit_payload["summary"]["positive_term_families"],
        "confounder_families": corpus_audit_payload["summary"]["confounder_families_documented"],
        "candidate_entries_for_review": len(candidates_out),
    }
    (SITE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print(f"Done in {time.time()-t0:.1f}s!")
    print(f"  site/data/structural_audit.json: {(SITE/'structural_audit.json').stat().st_size/1e6:.2f} MB")
    print(f"  site/data/corpus_audit.json    : {(SITE/'corpus_audit.json').stat().st_size/1e6:.2f} MB")
    print(f"  site/data/index.json           : {(SITE/'index.json').stat().st_size/1e6:.2f} MB")
    print(f"  Atlas graphs with evidenced terms: {len(gid_terms)} / {len(index)}")
    print(f"  Candidate entries for separate review: {len(candidates_out)}")

    # Persistent regression guard: reconcile against historical_exclusions.json & verify 0 reintroduced removals
    reg_script = Path(__file__).resolve().parent / "test_candidate_reconciliation.py"
    if reg_script.exists():
        import subprocess
        rc = subprocess.run(["python3", str(reg_script)], check=False).returncode
        if rc != 0:
            raise SystemExit(f"Candidate reconciliation regression check failed (exit {rc}); run reconcile_candidates_2d3d.py!")


if __name__ == "__main__":
    main()
