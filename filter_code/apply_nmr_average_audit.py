#!/usr/bin/env python3
"""Apply audited, conformer-scoped NMR average labels (`NMR ave`, `NMR ave of <parent>`,
and `bad for training`) to site/data/details/*.json, site/data/index.json, and
site/data/summary.json, and emit canonical site/data/nmr_average_audit.json.

Preserves ALL coordinates, downloads, prior curator flags (2IAE Ch N Model 1; 2RMI Ch A
Models 1..20), manual reviews, IDs, and unique graph/PDB counts (3,022 / 3,580).
NEVER flags parent PDBs, non-average ensemble members, unrelated graph instances,
or uncertain candidates.
"""

from __future__ import annotations

import glob
import json
from pathlib import Path
from typing import Any

BASE = Path("/home/wdzwjc/.gemini/antigravity/scratch/pdb_cp_finder")
SITE = BASE / "site"
DATA = SITE / "data"

DATA_VERSION = "20261207-1145-nmr-ave-audit"

# 1. CONFIRMED EMBEDDED AVERAGES INSIDE MULTI-MODEL ENSEMBLES (13 PDBs, 13 specific models)
CONFIRMED_EMBEDDED: list[dict[str, Any]] = [
    {
        "pdb_id": "1PQQ", "gid": "CP00767", "n_models": 21, "ave_model": "21", "subtype": "unminimized_coordinate_average",
        "evidence": "Explicit mmCIF _pdbx_nmr_representative.conformer_id=21, selection_criteria='average structure', conformers_calculated=20 vs submitted=21; corroborated by raw RMSD 0.0005 Å to exact mean of Models 1-20, 456 wwPDB bond outliers (median 0), 44 short bonds, 3 overlaps. Models 1-20 remain unflagged.",
        "source_tags": ["_pdbx_nmr_representative", "_pdbx_nmr_ensemble", "coord_mean_0.0005A", "wwPDB_bond_456"],
    },
    {
        "pdb_id": "1EWS", "gid": "CP02712", "n_models": 20, "ave_model": "20", "subtype": "unminimized_coordinate_average",
        "evidence": "Model 20 stores per-atom RMSF of Models 1-19 in its B-factor column (Pearson r=0.9926; mean B=1.26 vs 0.00 in Models 1-19), sits at the ensemble centroid (backbone RMSD 0.087 Å, 0.09x median; all-atom 0.202 Å, 0.11x), and shows severe unminimized averaging collapse (147 overlaps <0.85 Å, 58 short bonds, 96 wwPDB bond outliers vs 0 in Models 1-19). Models 1-19 remain unflagged.",
        "source_tags": ["bf_rmsf_r=0.9926", "coord_mean_0.087A_bb", "overlaps_147", "wwPDB_bond_96"],
    },
    {
        "pdb_id": "2J15", "gid": "CP01246", "n_models": 21, "ave_model": "21", "subtype": "unminimized_coordinate_average",
        "evidence": "Model 21 (20+1) stores per-atom RMSF of Models 1-20 in its B-factor column (Pearson r=0.9267; mean B=0.90 vs 0.00 in Models 1-20), sits at the ensemble centroid (backbone RMSD 0.044 Å, 0.065x median; all-atom 0.218 Å, 0.18x), and shows unminimized averaging distortion (24 overlaps <0.85 Å, 18 short bonds, 34 wwPDB bond outliers vs 0 in Models 1-20; 65 H vs 92 H). Models 1-20 remain unflagged.",
        "source_tags": ["bf_rmsf_r=0.9267", "coord_mean_0.044A_bb", "overlaps_24", "wwPDB_bond_34"],
    },
    {
        "pdb_id": "1NXN", "gid": "CP00845", "n_models": 20, "ave_model": "1", "subtype": "unminimized_coordinate_average",
        "evidence": "Model 1 carries unique non-zero per-residue B-factors on residues 2-9 (0.62-1.46 vs 0.00 in Models 2-20), sits at the cyclic-core centroid (core RMSD 0.284 Å vs 0.692 Å median, closer than any Model 2-20), and has 16 wwPDB covalent bond-shrinkage outliers down to 0.882 Å (DTR5.C-O 0.882 Å, LYS6.CG-CD 0.929 Å; 0 bond outliers in Models 2-20), demonstrating an unminimized average despite the 'closest to the average' representative dropdown. Models 2-20 remain unflagged.",
        "source_tags": ["unique_res_bf", "core_mean_0.284A", "wwPDB_bond_16_shrinkage"],
    },
    {
        "pdb_id": "1DU9", "gid": "CP02275", "n_models": 25, "ave_model": "1", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=1 ('minimized average structure'); corroborated by unique per-atom RMSF B-factors on Model 1 (r=0.8292; mean B=2.04 vs 0.00 in Models 2-25) and #1 rank closest to ensemble mean (all-atom 0.68x, backbone 0.58x median). Models 2-25 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "bf_rmsf_r=0.8292", "rank1_centroid"],
    },
    {
        "pdb_id": "1EMX", "gid": "CP02523", "n_models": 26, "ave_model": "26", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=26 ('minimized average structure'; 25+1 models); corroborated by unique per-atom RMSF B-factors on Model 26 (r=0.9659; mean B=0.83 vs 1.00 in Models 1-25) and #1 rank closest to ensemble mean (all-atom 0.54x, backbone 0.50x median). Models 1-25 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "bf_rmsf_r=0.9659", "rank1_centroid"],
    },
    {
        "pdb_id": "1MA2", "gid": "CP00275", "n_models": 31, "ave_model": "1", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=1 ('minimized average structure'; 30+1 models); corroborated by unique per-atom RMSF B-factors on Model 1 (r=0.9734; mean B=4.01 vs 0.00 in Models 2-31) and #1 rank closest to ensemble mean (all-atom 0.62x, backbone 0.57x median). Models 2-31 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "bf_rmsf_r=0.9734", "rank1_centroid"],
    },
    {
        "pdb_id": "1MA5", "gid": "CP00275", "n_models": 31, "ave_model": "1", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=1 ('minimized average structure'; 30+1 models); corroborated by unique per-atom RMSF B-factors on Model 1 (r=0.9823; mean B=3.24 vs 0.00 in Models 2-31) and #1 rank closest to ensemble mean (all-atom 0.53x, backbone 0.50x median). Models 2-31 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "bf_rmsf_r=0.9823", "rank1_centroid"],
    },
    {
        "pdb_id": "1PB5", "gid": "CP02708", "n_models": 16, "ave_model": "1", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=1 ('minimized average structure'; 15+1 models); corroborated by unique per-atom RMSF B-factors on Model 1 (r=0.9803; mean B=0.50 vs 0.00 in Models 2-16) and #1 rank closest to ensemble mean (all-atom 0.61x median). Models 2-16 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "bf_rmsf_r=0.9803", "rank1_centroid"],
    },
    {
        "pdb_id": "1Q2K", "gid": "CP02446", "n_models": 21, "ave_model": "1", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=1 ('minimized average structure'; 20+1 models); corroborated by unique per-atom RMSF B-factors on Model 1 (r=0.9654; mean B=0.69 vs 0.00 in Models 2-21) and #1 rank closest to ensemble mean (all-atom 0.62x, backbone 0.51x median). Models 2-21 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "bf_rmsf_r=0.9654", "rank1_centroid"],
    },
    {
        "pdb_id": "1RJI", "gid": "CP02434", "n_models": 21, "ave_model": "1", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=1 ('minimized average structure'; 20+1 models); corroborated by unique per-atom RMSF B-factors on Model 1 (r=0.9806; mean B=0.53 vs 0.00 in Models 2-21) and #1 rank closest to ensemble mean (all-atom 0.72x median). Models 2-21 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "bf_rmsf_r=0.9806", "rank1_centroid"],
    },
    {
        "pdb_id": "1YL8", "gid": "CP00812", "n_models": 21, "ave_model": "1", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=1 ('minimized average structure'; 20+1 models); corroborated by #1 rank closest to ensemble mean (all-atom 0.462 Å, 0.57x median; backbone 0.62x). Models 2-21 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "20+1_models", "rank1_centroid"],
    },
    {
        "pdb_id": "1YL9", "gid": "CP01001", "n_models": 21, "ave_model": "1", "subtype": "minimized_average",
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.conformer_id=1 ('minimized average structure'; 20+1 models); corroborated by #1 rank closest to ensemble mean (all-atom 0.380 Å, 0.54x median; backbone 0.51x). Models 2-21 remain unflagged.",
        "source_tags": ["MDLTYP_MINIMIZED_AVERAGE", "_pdbx_nmr_representative", "20+1_models", "rank1_centroid"],
    },
]

# 2A. CONFIRMED SEPARATELY DEPOSITED AVERAGES WITH VERIFIED PARENT ENSEMBLE (14 PDBs)
CONFIRMED_SEPARATE_PAIRED: list[dict[str, Any]] = [
    {
        "pdb_id": "1B5N", "gid": "CP00286", "parent_pdb": "1B1V", "parent_models": 30, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "mmCIF _pdbx_nmr_details.text / REMARK 210 explicitly states 'MEAN STRUCTURE'; same study/PMID 9988679 (30-model parent ensemble 1B1V); not a verbatim member copy (min member RMSD 1.513 Å). Parent 1B1V remains unflagged.",
    },
    {
        "pdb_id": "1CTI", "gid": "CP00040", "parent_pdb": "2CTI", "parent_models": 5, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Bidirectional _pdbx_database_related link (1CTI -> 2CTI 'ensemble', 2CTI -> 1CTI 'representative structure'), same deposition 1990-08-28 & PMID 2614837 explicitly describing the 'minimized mean structure'; backbone RMSD to 2CTI mean 0.409 Å (all-atom 0.913 Å < min member 1.151 Å). Parent 2CTI remains unflagged.",
    },
    {
        "pdb_id": "1CYA", "gid": "CP00002", "parent_pdb": "1CYB", "parent_models": 20, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='MINIMIZED AVERAGE' (MDLTYP MINIMIZED AVERAGE), linked via _pdbx_database_related to 20-model parent ensemble 1CYB (same study/PMID 2054356; RMSD to 1CYB mean 0.813 Å, bb 0.594 Å; not a member copy). Parent 1CYB and all unrelated CP00002 PDBs remain unflagged.",
    },
    {
        "pdb_id": "1EVB", "gid": "CP00162", "parent_pdb": "1EVA", "parent_models": 46, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Bidirectional _pdbx_database_related link to 46-model parent ensemble 1EVA (same dep 1996-02-14 & PMID 7749913); sits closer to 1EVA mean than any member (backbone RMSD 0.161 Å, all-atom 0.871 Å vs parent median 1.517 Å / min member 1.104 Å; 4 short bonds). Parent 1EVA remains unflagged.",
    },
    {
        "pdb_id": "1EVD", "gid": "CP00543", "parent_pdb": "1EVC", "parent_models": 48, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Linked via _pdbx_database_related (content_type='ensemble') to 48-model parent ensemble 1EVC (same dep 1996-02-14 & PMID 7749913); sits closer to 1EVC mean than any member (backbone RMSD 0.253 Å, all-atom 1.005 Å vs parent median 1.599 Å / min member 1.157 Å). Parent 1EVC remains unflagged.",
    },
    {
        "pdb_id": "1GJE", "gid": "CP00237", "parent_pdb": "1IMW", "parent_models": 20, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Explicit _struct.title='Peptide Antagonist of IGFBP-1, Minimized Average Structure'; linked via _pdbx_database_related to 20-model parent ensemble 1IMW (same dep 2001-05-11 & PMID 11456486; not a member copy). Parent 1IMW remains unflagged.",
    },
    {
        "pdb_id": "1GJF", "gid": "CP00232", "parent_pdb": "1IN2", "parent_models": 20, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Explicit _struct.title='..., Minimized Average Structure'; linked via _pdbx_database_related to 20-model parent ensemble 1IN2 (same dep 2001-05-11 & PMID 11456486); closer to 1IN2 mean (1.378 Å) than any member (min member 1.589 Å, median 2.021 Å). Parent 1IN2 remains unflagged.",
    },
    {
        "pdb_id": "1GJG", "gid": "CP00230", "parent_pdb": "1IN3", "parent_models": 20, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Explicit _struct.title='..., Minimized Average Structure'; linked via _pdbx_database_related to 20-model parent ensemble 1IN3 (same dep 2001-05-11 & PMID 11456486; not a member copy). Parent 1IN3 remains unflagged.",
    },
    {
        "pdb_id": "1K48", "gid": "CP00302", "parent_pdb": "1JJZ", "parent_models": 20, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Explicit mmCIF _struct.pdbx_model_type_details='minimized average' and _pdbx_nmr_representative.selection_criteria='minimized average structure'; linked via _pdbx_database_related to 20-model parent ensemble 1JJZ (same PMID 11888199); sequence-aligned RMSD to 1JJZ mean 0.454 Å (bb 0.229 Å) < min 1JJZ member 0.466 Å. Parent 1JJZ remains unflagged.",
    },
    {
        "pdb_id": "1NIL", "gid": "CP00097", "parent_pdb": "1NIM", "parent_models": 25, "subtype": "unminimized_coordinate_average", "prior_labeled": True,
        "evidence": "Bidirectional _pdbx_database_related link to 25-model parent ensemble 1NIM (same dep 1995-10-05 & PMID 8845350); corroborated as unminimized coordinate average (RMSD to 1NIM mean 0.237 Å, bb 0.079 Å vs parent median 1.856 Å; 29 overlaps <0.85 Å, 39 short bonds, 72 wwPDB bond outliers, 43 angle outliers). Parent 1NIM and unrelated CP00097 PDBs remain unflagged.",
    },
    {
        "pdb_id": "1OMB", "gid": "CP02719", "parent_pdb": "1OMA", "parent_models": 21, "subtype": "minimized_average", "prior_labeled": False,
        "evidence": "NEWLY IDENTIFIED: Bidirectional _pdbx_database_related link to 21-model parent ensemble 1OMA (48 res, outside ≤256 HA atlas; same dep 1993-09-09 & PMID 8241166); corroborated by parent-ensemble per-atom RMSF stored in 1OMB B-factor column (Pearson r=0.9969; mean B=1.45) and centroid RMSD 0.667 Å (bb 0.357 Å vs parent median 1.583 Å, closer than every member).",
    },
    {
        "pdb_id": "1SOC", "gid": "CP00048", "parent_pdb": "2SOC", "parent_models": 2, "subtype": "minimized_average", "prior_labeled": False,
        "evidence": "NEWLY IDENTIFIED: Explicit _struct.title='..., MINIMIZED AVERAGE BETA-SHEET STRUCTURE', bidirectional _pdbx_database_related link to 2SOC ('ensemble', same dep 1996-11-26 & PMID 9063871 contrasting single-average vs multiconformational equilibrium). Parent 2SOC and unrelated CP00048 PDBs remain unflagged.",
    },
    {
        "pdb_id": "1TCG", "gid": "CP00290", "parent_pdb": "1TCJ", "parent_models": 10, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Bidirectional _pdbx_database_related link to 10-model parent ensemble 1TCJ (same dep 1992-12-12 & PMID 1335283); corroborated by parent-ensemble per-atom RMSF in 1TCG B-factor column (Pearson r=0.9798; mean B=0.94) and centroid RMSD 0.657 Å (bb 0.314 Å vs parent median 1.188 Å, closer than every member). Parent 1TCJ remains unflagged.",
    },
    {
        "pdb_id": "1TCH", "gid": "CP00284", "parent_pdb": "1TCK", "parent_models": 10, "subtype": "minimized_average", "prior_labeled": True,
        "evidence": "Bidirectional _pdbx_database_related link to 10-model parent ensemble 1TCK (same dep 1992-12-12 & PMID 1335283); corroborated by parent-ensemble per-atom RMSF in 1TCH B-factor column (Pearson r=0.9831; mean B=0.92) and centroid RMSD 0.677 Å (bb 0.299 Å vs parent median 1.205 Å, closer than every member). Parent 1TCK remains unflagged.",
    },
]

# 2B. CONFIRMED STANDALONE SEPARATELY DEPOSITED MINIMIZED AVERAGES (NO PARENT ENSEMBLE DEPOSITED, 9 PDBs)
CONFIRMED_SEPARATE_STANDALONE: list[dict[str, Any]] = [
    {
        "pdb_id": "1DSC", "gid": "CP00003", "subtype": "minimized_average",
        "evidence": "Explicit _struct.title='..., MINIMIZED AVERAGE STRUCTURE' and _pdbx_nmr_ensemble.conformer_selection_criteria='MINIMIZED AVERAGE' (1 model submitted; 3 wwPDB bond / 20 angle outliers; no paired parent ensemble deposited). Unrelated CP00003 PDBs remain unflagged.",
    },
    {
        "pdb_id": "1DSD", "gid": "CP00003", "subtype": "minimized_average",
        "evidence": "Explicit _struct.title='..., MINIMIZED AVERAGE STRUCTURE' and _pdbx_nmr_ensemble.conformer_selection_criteria='MINIMIZED AVERAGE' (1 model submitted; 3 wwPDB bond / 15 angle outliers; no paired parent ensemble deposited). Unrelated CP00003 PDBs remain unflagged.",
    },
    {
        "pdb_id": "1HP9", "gid": "CP02180", "subtype": "minimized_average",
        "evidence": "Explicit _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.selection_criteria='minimized average structure' (20 calculated, 1 submitted; no paired parent ensemble deposited).",
    },
    {
        "pdb_id": "1IM7", "gid": "CP01129", "subtype": "minimized_average",
        "evidence": "Explicit _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.selection_criteria='minimized average structure' (50 calculated, 1 submitted; wild-type sequence distinct from mutated analogs 1J8N-1JDK in PMID 12381305; no parent ensemble deposited).",
    },
    {
        "pdb_id": "1LCM", "gid": "CP00771", "subtype": "minimized_average",
        "evidence": "Explicit _struct.title='NMR minimized average structure of microcystin-LR' and _pdbx_nmr_ensemble.conformer_selection_criteria='MINIMIZED AVERAGE' (1 model submitted; no paired parent ensemble deposited).",
    },
    {
        "pdb_id": "1WO0", "gid": "CP00058", "subtype": "minimized_average",
        "evidence": "Explicit _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.selection_criteria='minimized average structure' (Tachyplesin I in H2O; 1 model submitted; no paired parent ensemble deposited). Unrelated CP00058 PDBs (2MDB, 2RTV) remain unflagged.",
    },
    {
        "pdb_id": "1WO1", "gid": "CP00058", "subtype": "minimized_average",
        "evidence": "Explicit _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.selection_criteria='minimized average structure' (Tachyplesin I in DPC micelles; 1 model submitted; no paired parent ensemble deposited). Unrelated CP00058 PDBs (2MDB, 2RTV) remain unflagged.",
    },
    {
        "pdb_id": "2JNR", "gid": "CP02038", "subtype": "minimized_average",
        "evidence": "Explicit _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.selection_criteria='minimized average structure' (1 model submitted; 4 short bonds, 1 bond / 6 angle wwPDB outliers; no parent ensemble deposited).",
    },
    {
        "pdb_id": "2JSB", "gid": "CP02234", "subtype": "minimized_average",
        "evidence": "Explicit _struct.pdbx_model_type_details='minimized average' (MDLTYP MINIMIZED AVERAGE) and _pdbx_nmr_representative.selection_criteria='minimized average structure' (500 calculated, 1 submitted; no parent ensemble deposited).",
    },
]

# 3. SEPARATED UNCERTAIN / UNRESOLVED CANDIDATES FOR REVIEW (NOT FLAGGED bad for training!)
UNCERTAIN_LEGACY_COMPANIONS: dict[str, dict[str, Any]] = {
    "1KB7": {
        "gid": "CP00242", "parent_pdb": "1KB8", "parent_models": 33, "prior_labeled": True,
        "reason": "Bidirectional _pdbx_database_related link to 33-model 1KB8 (same dep 1995-10-05 & PMID 8845350 as confirmed unminimized average 1NIL/1NIM; not a verbatim member copy), but header/MDLTYP/REMARK 210 omit explicit 'average' wording, B=0.00, and all-atom RMSD to 1KB8 mean (1.527 Å) is not closer than parent members (p_min=0.663 Å; closest to m18 at 0.994 Å). Separated for review rather than auto-flagged bad for training.",
    },
    "1PAK": {
        "gid": "CP00097", "parent_pdb": "1PAJ", "parent_models": 12, "prior_labeled": True,
        "reason": "Bidirectional _pdbx_database_related link to 12-model 1PAJ (same dep 1993-08-25 & PMID 8257679; not a verbatim copy; RMSD to 1PAJ mean 1.873 Å < p_min 2.059 Å, p_med 3.120 Å), but header/MDLTYP/REMARK 210 omit explicit 'average' wording and B=0.00. Separated for review rather than auto-flagged bad for training.",
    },
    "1PAN": {
        "gid": "CP00246", "parent_pdb": "1PAO", "parent_models": 33, "prior_labeled": True,
        "reason": "Bidirectional _pdbx_database_related link to 33-model 1PAO (same dep 1995-10-05 & PMID 8845350; not a verbatim copy), but header/MDLTYP/REMARK 210 omit explicit 'average' wording, B=0.00, and all-atom RMSD to 1PAO mean (1.591 Å) equals parent median (1.585 Å; closest to m17 at 1.080 Å). Separated for review rather than auto-flagged bad for training.",
    },
    "1RPB": {
        "gid": "CP00272", "parent_pdb": "1RPC", "parent_models": 20, "prior_labeled": True,
        "reason": "Bidirectional _pdbx_database_related link to 20-model 1RPC (same dep 1993-08-31 & PMID 8286361; not a verbatim copy), but header/MDLTYP/REMARK 210 omit explicit 'average' wording, B=0.00, and RMSD to 1RPC mean (1.989 Å) exceeds parent median (1.841 Å; closest to m12 at 1.670 Å). Separated for review rather than auto-flagged bad for training.",
    },
}

UNCERTAIN_EMBEDDED_CANDIDATES: list[dict[str, Any]] = [
    {
        "pdb_id": "2LP8", "gid": "CP01909", "n_models": 21, "suspect_model": "21",
        "reason": "21 submitted models (20+1) and Model 21 is #1 closest to mean (all-atom 0.43x, backbone 0.45x median), but MDLTYP is empty, _pdbx_nmr_representative cites Model 1 ('closest to the average'), B-factors are identical across all 21 models, and 0 bond outliers. Model count + low RMSD alone do not prove an average.",
    },
    {
        "pdb_id": "2MYL", "gid": "CP02089", "n_models": 20, "suspect_model": "1",
        "reason": "mmCIF declares MDLTYP MINIMIZED AVERAGE and _struct.pdbx_model_details='minimized average structure, model1', but standard K=20 ensemble, identical B-factors (35.69) across all 20 models, and modest centroid rank (rk_all=1 at 0.79x, rk_bb=4 at 0.81x median).",
    },
    {
        "pdb_id": "2MYM", "gid": "CP02105", "n_models": 20, "suspect_model": "15",
        "reason": "mmCIF declares MDLTYP MINIMIZED AVERAGE and _struct.pdbx_model_details='minimized average structure, model15', but standard K=20 ensemble, identical B-factors (38.65) across all 20 models, and rk_all=2 (0.75x) / rk_bb=1 (0.61x) — unusual middle position requires primary-source verification.",
    },
    {
        "pdb_id": "2RPS", "gid": "CP02647", "n_models": 20, "suspect_model": "1",
        "reason": "mmCIF declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but standard K=20 ensemble, B=0.00 across all 20 models, and modest centroid ratio (rk_all=1 at 0.80x, rk_bb=2 at 0.80x median).",
    },
    {
        "pdb_id": "2B5P", "gid": "CP00945", "n_models": 16, "suspect_model": "1",
        "reason": "Conotoxin series (2B5P/2B5Q/2IFI-2IHA): declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 11/16 all-atom (1.08x median; rk_bb=1 at 0.58x).",
    },
    {
        "pdb_id": "2B5Q", "gid": "CP00944", "n_models": 15, "suspect_model": "1",
        "reason": "Conotoxin series: declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 2/15 all-atom (0.89x) and 5/15 backbone (0.90x).",
    },
    {
        "pdb_id": "2IFI", "gid": "CP01044", "n_models": 15, "suspect_model": "1",
        "reason": "Conotoxin series: declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 6/15 all-atom (0.88x) and 11/15 backbone (1.09x).",
    },
    {
        "pdb_id": "2IFJ", "gid": "CP01094", "n_models": 16, "suspect_model": "1",
        "reason": "Conotoxin series: declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 2/16 all-atom (0.74x) and 3/16 backbone (0.67x).",
    },
    {
        "pdb_id": "2IFZ", "gid": "CP01095", "n_models": 15, "suspect_model": "1",
        "reason": "Conotoxin series: declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 1/15 (0.68x) with K=15.",
    },
    {
        "pdb_id": "2IGU", "gid": "CP01068", "n_models": 14, "suspect_model": "1",
        "reason": "Conotoxin series: declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 7/14 all-atom (0.99x) and 12/14 backbone (1.19x).",
    },
    {
        "pdb_id": "2IH6", "gid": "CP00907", "n_models": 16, "suspect_model": "1",
        "reason": "Conotoxin series: declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 7/16 all-atom (0.95x) and 14/16 backbone (1.23x).",
    },
    {
        "pdb_id": "2IH7", "gid": "CP00908", "n_models": 15, "suspect_model": "1",
        "reason": "Conotoxin series: declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 3/15 all-atom (0.82x) and 7/15 backbone (0.92x).",
    },
    {
        "pdb_id": "2IHA", "gid": "CP00946", "n_models": 16, "suspect_model": "1",
        "reason": "Conotoxin series: declares MDLTYP MINIMIZED AVERAGE and rep=1:'minimized average structure', but B=0.00 on all models and Model 1 ranks 11/16 all-atom (1.14x) and 15/16 backbone (1.18x).",
    },
]

SPECIAL_NON_AVERAGE_NOTES: list[dict[str, Any]] = [
    {
        "pdb_id": "1OLN", "gid": "CP00093", "classification": "not_nmr_average_rigid_crystal_dock",
        "reason": "Header lists EXPDTA='SOLUTION NMR; THEORETICAL MODEL' and MDLTYP='MINIMIZED AVERAGE', but REMARK 3 explicitly states 'THE COORDINATES OF THE ANTIBIOTIC THIOSTREPTON (CHAIN B) WERE FROM PDB ENTRY 1E9W' (crystal coordinates held rigid during docking). Not an NMR average of the cyclic peptide.",
    },
    {
        "pdb_ids": ["5LFH", "8IL1", "8IL2", "8IL6", "8X3N", "8X40", "9IKO", "9ILX", "9WXX", "9WXY"],
        "classification": "ruled_out_mislabeled_onedep_dropdown",
        "reason": "10 modern ensembles (K=10 or K=20) with no MDLTYP where _pdbx_nmr_representative.selection_criteria='minimized average structure' on Model 1, but Model 1 ranks 4-19/20 (0.71-1.84x median RMSD to mean) with normal ensemble B-factors — normal ensemble conformers, NOT averages.",
    },
    {
        "pdb_ids": ["8Q1L", "8S2A", "8S2B", "8S2C", "8S2D", "8S4L", "8S8N", "9EPS"],
        "classification": "ruled_out_k11_non_average_model1",
        "reason": "8 K=11 lipopeptide ensembles where Model 1 is the furthest conformer from Models 2-11 (1.24-2.84x median RMSD to mean) — NOT an average.",
    },
]


def main() -> None:
    manifest = json.load(open(BASE / "atlas_nmr_manifest.json"))
    denoms = manifest["denominators"]

    emb_map = {x["pdb_id"]: x for x in CONFIRMED_EMBEDDED}
    sep_par_map = {x["pdb_id"]: x for x in CONFIRMED_SEPARATE_PAIRED}
    sep_std_map = {x["pdb_id"]: x for x in CONFIRMED_SEPARATE_STANDALONE}

    # Track per-group summary for index.json export metadata
    group_nmr_ave_pdbs: dict[str, list[str]] = {}
    group_emb_ave_models: dict[str, list[str]] = {}
    group_bad_conformers: dict[str, list[str]] = {}

    n_emb_applied = 0
    n_sep_par_applied = 0
    n_sep_std_applied = 0
    n_unc_updated = 0
    n_prior_preserved = 0

    for detail_path in sorted(glob.glob(str(DATA / "details" / "*.json"))):
        chunk = json.load(open(detail_path))
        changed = False
        for gid, det in chunk.items():
            for inst in det.get("instances", []):
                pid = inst["pdb_id"]
                nc = inst.get("n_copies", 1)

                # First clean any previous nmr_ave-sourced entries in training_flags (preserving prior curator flags like 2IAE / 2RMI!)
                old_tf = inst.get("training_flags") or {}
                kept_tf = {
                    k: v for k, v in old_tf.items()
                    if not (isinstance(v, dict) and v.get("nmr_ave_kind"))
                }
                if kept_tf:
                    n_prior_preserved += len(kept_tf)

                # Clear stale embedded_nmr_ave_models / nmr_avg_standalone before re-applying cleanly
                inst.pop("embedded_nmr_ave_models", None)
                inst.pop("embedded_nmr_ave_note", None)
                inst.pop("nmr_avg_standalone", None)
                inst.pop("nmr_avg_confirmed", None)

                if pid in emb_map:
                    spec = emb_map[pid]
                    am = spec["ave_model"]
                    for ci in range(nc):
                        kept_tf[f"{ci}:{am}"] = {
                            "label": "bad for training",
                            "nmr_ave_label": "NMR ave",
                            "nmr_ave_kind": "embedded_average",
                            "nmr_ave_subtype": spec["subtype"],
                            "nmr_ave_parent": None,
                            "reason": f"Deposited embedded NMR average ({spec['subtype'].replace('_', ' ')}) at Model {am} of {spec['n_models']}. {spec['evidence']}",
                        }
                    inst["training_flags"] = kept_tf
                    inst["embedded_nmr_ave_models"] = [am]
                    inst["embedded_nmr_ave_note"] = spec["evidence"]
                    group_emb_ave_models.setdefault(gid, []).append(f"{pid}:Model {am}")
                    n_emb_applied += nc
                    changed = True

                elif pid in sep_par_map:
                    spec = sep_par_map[pid]
                    par = spec["parent_pdb"]
                    lbl_ave = f"NMR ave of {par}"
                    for ci in range(nc):
                        kept_tf[f"{ci}:1"] = {
                            "label": "bad for training",
                            "nmr_ave_label": lbl_ave,
                            "nmr_ave_kind": "separate_average_paired",
                            "nmr_ave_subtype": spec["subtype"],
                            "nmr_ave_parent": par,
                            "reason": f"Separately deposited {spec['subtype'].replace('_', ' ')} ({lbl_ave}; parent has {spec['parent_models']} models). {spec['evidence']}",
                        }
                    inst["training_flags"] = kept_tf
                    inst["nmr_avg_of"] = par
                    inst["nmr_avg_type"] = "NMR ave"
                    inst["nmr_avg_confirmed"] = True
                    inst["nmr_avg_note"] = spec["evidence"]
                    group_nmr_ave_pdbs.setdefault(gid, []).append(f"{pid} (NMR ave of {par})")
                    n_sep_par_applied += nc
                    changed = True

                elif pid in sep_std_map:
                    spec = sep_std_map[pid]
                    for ci in range(nc):
                        kept_tf[f"{ci}:1"] = {
                            "label": "bad for training",
                            "nmr_ave_label": "NMR ave",
                            "nmr_ave_kind": "separate_average_standalone",
                            "nmr_ave_subtype": spec["subtype"],
                            "nmr_ave_parent": None,
                            "reason": f"Separately deposited standalone NMR minimized average (no parent ensemble deposited). {spec['evidence']}",
                        }
                    inst["training_flags"] = kept_tf
                    inst["nmr_avg_standalone"] = True
                    inst["nmr_avg_type"] = "NMR ave"
                    inst["nmr_avg_confirmed"] = True
                    inst["nmr_avg_note"] = spec["evidence"]
                    group_nmr_ave_pdbs.setdefault(gid, []).append(f"{pid} (NMR ave)")
                    n_sep_std_applied += nc
                    changed = True

                elif pid in UNCERTAIN_LEGACY_COMPANIONS:
                    spec = UNCERTAIN_LEGACY_COMPANIONS[pid]
                    # Do NOT flag bad for training or claim confirmed NMR ave!
                    if kept_tf:
                        inst["training_flags"] = kept_tf
                    else:
                        inst.pop("training_flags", None)
                    inst["nmr_avg_of"] = spec["parent_pdb"]
                    inst["nmr_avg_type"] = "NMR companion (unverified)"
                    inst["nmr_avg_confirmed"] = False
                    inst["nmr_avg_note"] = spec["reason"]
                    n_unc_updated += 1
                    changed = True
                else:
                    if kept_tf:
                        inst["training_flags"] = kept_tf

                # Record group-level bad conformer summary for CSV/JSON exports
                for k, v in (inst.get("training_flags") or {}).items():
                    ci_s, m_s = k.split(":", 1)
                    cm = inst.get("copies_meta") or []
                    ch_s = ",".join(cm[int(ci_s)]["ch"]) if int(ci_s) < len(cm) else ",".join(inst.get("displayed_chains") or inst.get("auth_chains") or [])
                    tag = v.get("nmr_ave_label") or v.get("label") or "bad for training"
                    group_bad_conformers.setdefault(gid, []).append(f"{pid} Ch {ch_s} Model {m_s} [{tag}; bad for training]")

            # Harmonize legacy group-level audit_note strings for reclassified unverified companions & confirmed NMR ave
            an = det.get("audit_note") or ""
            if "Companion NMR average" in an:
                if gid == "CP00097":
                    det["audit_note"] = (
                        "High Confidence (polypeptide_macrocycle): 2 independent NMR ensembles (1NIM, 1PAJ). "
                        "1NIL is a confirmed NMR ave of 1NIM (bad for training; uncounted). "
                        "1PAK is a linked NMR companion of 1PAJ separated for review (unverified; not flagged bad for training; uncounted)."
                    )
                    changed = True
                elif gid in ("CP00242", "CP00246", "CP00272"):
                    unc_inst = next((x for x in det.get("instances", []) if x["pdb_id"] in UNCERTAIN_LEGACY_COMPANIONS), None)
                    if unc_inst:
                        up = unc_inst["pdb_id"]
                        pp = UNCERTAIN_LEGACY_COMPANIONS[up]["parent_pdb"]
                        det["audit_note"] = (
                            f"High Confidence (polypeptide_macrocycle): complete single-component cyclic peptide / macrocycle. "
                            f"Linked NMR companion entry {up} (companion of {pp}, uncounted) is separated for review (unverified; not flagged bad for training)."
                        )
                        changed = True
                else:
                    # Confirmed legacy paired average: update wording "(avg of X)" -> "(NMR ave of X; bad for training)"
                    import re as _re
                    new_an = _re.sub(r"\(avg of ([A-Z0-9]{4})\)", r"(NMR ave of \1; bad for training)", an)
                    if new_an != an:
                        det["audit_note"] = new_an
                        changed = True

        if changed:
            with open(detail_path, "w") as f:
                json.dump(chunk, f, separators=(",", ":"))

    # Update index.json export-helper fields ONLY (keep all existing IDs, all_pdbs, avg_pdbs, counts untouched!)
    idx = json.load(open(DATA / "index.json"))
    for it in idx:
        gid = it["id"]
        if gid in group_nmr_ave_pdbs:
            it["nmr_ave_pdbs"] = sorted(set(group_nmr_ave_pdbs[gid]))
        else:
            it.pop("nmr_ave_pdbs", None)
        if gid in group_emb_ave_models:
            it["emb_nmr_ave"] = sorted(set(group_emb_ave_models[gid]))
        else:
            it.pop("emb_nmr_ave", None)
        if gid in group_bad_conformers:
            it["bad_conf"] = group_bad_conformers[gid]
        else:
            it.pop("bad_conf", None)
    with open(DATA / "index.json", "w") as f:
        json.dump(idx, f, separators=(",", ":"))

    # Emit canonical site/data/nmr_average_audit.json
    audit_report = {
        "schema_version": "1.0",
        "generated_at": DATA_VERSION,
        "audited_denominators": {
            "confirmed_atlas_graphs_total": len(idx),
            "nmr_graphs_audited": denoms["nmr_graphs"],
            "nmr_pdb_instances_audited": denoms["nmr_instances"],
            "nmr_unique_pdbs_audited": denoms["nmr_unique_pdbs"],
            "nmr_single_model_pdbs_audited": denoms["nmr_single_model_pdbs"],
            "nmr_multi_model_pdbs_audited": denoms["nmr_multi_model_pdbs"],
            "nmr_au_copies_audited": denoms["nmr_copies"],
            "nmr_copy_model_conformers_audited": denoms["nmr_conformers"],
            "skipped_or_failed": 0,
        },
        "confirmed_counts": {
            "embedded_average_pdbs": len(CONFIRMED_EMBEDDED),
            "embedded_average_conformers_flagged": n_emb_applied,
            "separate_paired_average_pdbs": len(CONFIRMED_SEPARATE_PAIRED),
            "separate_paired_average_conformers_flagged": n_sep_par_applied,
            "separate_standalone_average_pdbs": len(CONFIRMED_SEPARATE_STANDALONE),
            "separate_standalone_average_conformers_flagged": n_sep_std_applied,
            "total_nmr_ave_conformers_flagged": n_emb_applied + n_sep_par_applied + n_sep_std_applied,
            "prior_curator_flags_preserved": n_prior_preserved,
            "total_bad_for_training_conformers_atlas": n_emb_applied + n_sep_par_applied + n_sep_std_applied + n_prior_preserved,
        },
        "uncertain_counts": {
            "legacy_paired_companions_unverified": len(UNCERTAIN_LEGACY_COMPANIONS),
            "embedded_multimodel_candidates_unverified": len(UNCERTAIN_EMBEDDED_CANDIDATES),
        },
        "confirmed_embedded_averages": CONFIRMED_EMBEDDED,
        "confirmed_separate_paired_averages": CONFIRMED_SEPARATE_PAIRED,
        "confirmed_separate_standalone_averages": CONFIRMED_SEPARATE_STANDALONE,
        "uncertain_legacy_companions_for_review": [
            {"pdb_id": k, **v} for k, v in sorted(UNCERTAIN_LEGACY_COMPANIONS.items())
        ],
        "uncertain_embedded_candidates_for_review": UNCERTAIN_EMBEDDED_CANDIDATES,
        "ruled_out_controls": SPECIAL_NON_AVERAGE_NOTES,
    }
    with open(DATA / "nmr_average_audit.json", "w") as f:
        json.dump(audit_report, f, indent=2)

    # Update summary.json (keep 3,022 / 3,580 untouched!)
    summ = json.load(open(DATA / "summary.json"))
    summ["data_version"] = DATA_VERSION
    summ["curator_training_flags"] = {
        "flagged_conformers": n_emb_applied + n_sep_par_applied + n_sep_std_applied + n_prior_preserved,
        "prior_curator_geometry_flags": n_prior_preserved,
        "nmr_average_flags": n_emb_applied + n_sep_par_applied + n_sep_std_applied,
        "scope": "conformer (PDB / AU copy / model) — never leaks onto parent PDBs, non-average ensemble members, or unrelated graph instances",
        "entries": {
            "CP00778/2IAE": ["copy 1 (Ch N) model 1 only; Ch M unflagged"],
            "CP02688/2RMI": ["copy 0 (Ch A) models 1..20 individually (20/20)"],
            "confirmed_embedded_nmr_averages": [f"{x['gid']}/{x['pdb_id']} Model {x['ave_model']}/{x['n_models']} (NMR ave, bad for training)" for x in CONFIRMED_EMBEDDED],
            "confirmed_separate_paired_nmr_averages": [f"{x['gid']}/{x['pdb_id']} (NMR ave of {x['parent_pdb']}, bad for training)" for x in CONFIRMED_SEPARATE_PAIRED],
            "confirmed_separate_standalone_nmr_averages": [f"{x['gid']}/{x['pdb_id']} (NMR ave, bad for training)" for x in CONFIRMED_SEPARATE_STANDALONE],
        },
    }
    summ["nmr_average_audit"] = {
        "audit_file": "data/nmr_average_audit.json",
        "nmr_graphs_audited": denoms["nmr_graphs"],
        "nmr_unique_pdbs_audited": denoms["nmr_unique_pdbs"],
        "nmr_copies_audited": denoms["nmr_copies"],
        "nmr_conformers_audited": denoms["nmr_conformers"],
        "confirmed_embedded_averages": len(CONFIRMED_EMBEDDED),
        "confirmed_separate_paired_averages": len(CONFIRMED_SEPARATE_PAIRED),
        "confirmed_separate_standalone_averages": len(CONFIRMED_SEPARATE_STANDALONE),
        "uncertain_for_review": len(UNCERTAIN_LEGACY_COMPANIONS) + len(UNCERTAIN_EMBEDDED_CANDIDATES),
        "regression_check": "filter_code/test_nmr_average_audit.py",
    }
    with open(DATA / "summary.json", "w") as f:
        json.dump(summ, f, indent=2)

    print(
        f"DONE! Embedded={n_emb_applied}, Separate-Paired={n_sep_par_applied}, "
        f"Separate-Standalone={n_sep_std_applied}, Prior-Preserved={n_prior_preserved} "
        f"(Total flagged conformers={n_emb_applied + n_sep_par_applied + n_sep_std_applied + n_prior_preserved}); "
        f"Uncertain legacy companions updated={n_unc_updated}."
    )


if __name__ == "__main__":
    main()
