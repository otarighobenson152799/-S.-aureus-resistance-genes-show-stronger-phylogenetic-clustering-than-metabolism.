#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Project: Infection-Site Flux Bottlenecks & Conditional Synthetic Lethality
# OS: Ubuntu Linux
# ==============================================================================

# --- USER CONFIGURATION (Edit paths if needed) ---
MODEL_DIR="./models"                  # Folder containing your 3,699 .xml/.sbml files
METADATA_CSV="./metadata.csv"         # Optional: CSV with genome_id, mec_status, CC
OUT_DIR="./niche_mechanistic_results"
ENV_NAME="mrsa_niche_env"
N_JOBS=-2                             # Uses all CPU cores minus 1

mkdir -p "$OUT_DIR"

echo "[1/4] Checking Python / Conda environment..."
if command -v mamba &> /dev/null; then
    PKG_MGR="mamba"
elif command -v conda &> /dev/null; then
    PKG_MGR="conda"
else
    PKG_MGR="venv"
fi

if [ "$PKG_MGR" != "venv" ]; then
    eval "$($PKG_MGR shell.bash hook)"
    if ! $PKG_MGR env list | grep -q "$ENV_NAME"; then
        echo "Creating $PKG_MGR environment '$ENV_NAME'..."
        $PKG_MGR create -y -n "$ENV_NAME" python=3.11 cobra scipy pandas numpy joblib statsmodels
    fi
    $PKG_MGR activate "$ENV_NAME"
else
    if [ ! -d "$ENV_NAME" ]; then
        echo "Creating Python venv '$ENV_NAME'..."
        python3 -m venv "$ENV_NAME"
    fi
    source "$ENV_NAME/bin/activate"
    pip install --upgrade pip
    pip install cobra scipy pandas numpy joblib statsmodels
fi

echo "[2/4] Writing Python mechanistic flux & essentiality engine..."
cat << 'PYEOF' > "$OUT_DIR/niche_flux_engine.py"
import os
import sys
import glob
import json
import warnings
import numpy as np
import pandas as pd
import cobra
from cobra.flux_analysis import single_reaction_deletion
from joblib import Parallel, delayed

warnings.filterwarnings("ignore")
cobra.Configuration().solver = "highs"

MODEL_DIR = sys.argv[1]
OUT_DIR = sys.argv[2]
N_JOBS = int(sys.argv[3])

# Core inorganic ions, water, protons, and essential cofactors required by un-gap-filled CarveMe models
BASE_MINERALS = {
    "EX_h2o_e": -1000.0, "EX_h_e": -1000.0, "EX_pi_e": -1000.0, "EX_so4_e": -1000.0,
    "EX_nh4_e": -1000.0, "EX_k_e": -1000.0, "EX_na1_e": -1000.0, "EX_cl_e": -1000.0,
    "EX_mg2_e": -1000.0, "EX_ca2_e": -1000.0, "EX_fe2_e": -10.0, "EX_fe3_e": -10.0,
    "EX_zn2_e": -10.0, "EX_mn2_e": -10.0, "EX_cu2_e": -10.0, "EX_cobalt2_e": -10.0,
    "EX_mobd_e": -10.0, "EX_ni2_e": -10.0, "EX_thm_e": -1.0, "EX_nac_e": -1.0,
    "EX_pnto__R_e": -1.0, "EX_ribflv_e": -1.0, "EX_btn_e": -1.0, "EX_fol_e": -1.0,
    "EX_pydxn_e": -1.0, "EX_ura_e": -1.0, "EX_gua_e": -1.0, "EX_ade_e": -1.0
}

COMMON_AMINO_ACIDS = [
    "EX_ala__L_e", "EX_arg__L_e", "EX_asn__L_e", "EX_asp__L_e", "EX_cys__L_e",
    "EX_gln__L_e", "EX_glu__L_e", "EX_gly_e", "EX_his__L_e", "EX_ile__L_e",
    "EX_leu__L_e", "EX_lys__L_e", "EX_met__L_e", "EX_phe__L_e", "EX_pro__L_e",
    "EX_ser__L_e", "EX_thr__L_e", "EX_trp__L_e", "EX_tyr__L_e", "EX_val__L_e"
]

# Five physiologically grounded host-niche media definitions
NICHES = {
    "1_rich_control": {
        "open_all": True,
        "overrides": {"EX_glc__D_e": -10.0, "EX_o2_e": -20.0}
    },
    "2_sepsis_serum_lactate": {
        "open_all": False,
        "aa_bound": -1.0,
        "overrides": {
            "EX_glc__D_e": -5.0,    # Physiological blood glucose (~5 mM)
            "EX_lac__L_e": -4.0,    # Sepsis hyperlactatemia
            "EX_o2_e": -15.0,       # Aerobic bloodstream
            "EX_fe2_e": -0.05,      # Transferrin iron restriction
            "EX_fe3_e": -0.05
        }
    },
    "3_hypoxic_abscess": {
        "open_all": False,
        "aa_bound": -1.5,
        "overrides": {
            "EX_glc__D_e": -0.5,    # Glucose-depleted abscess core
            "EX_lac__L_e": -10.0,   # High host/bacterial L-lactate
            "EX_lac__D_e": -5.0,    # Bacterial D-lactate pool
            "EX_o2_e": -0.2,        # Severe hypoxia
            "EX_no_e": -1.0,        # Host iNOS nitric oxide stress
            "EX_fe2_e": -0.01,
            "EX_fe3_e": -0.01
        }
    },
    "4_macrophage_phagolysosome": {
        "open_all": False,
        "aa_bound": -2.0,           # Host-derived peptides/amino acids
        "overrides": {
            "EX_glc__D_e": -0.1,    # Glucose-starved phagosome
            "EX_lac__L_e": -2.0,
            "EX_o2_e": -2.0,
            "EX_h2o2_e": -1.0,      # Oxidative burst proxy
            "EX_fe2_e": -0.005,     # NRAMP1 iron/manganese starvation
            "EX_fe3_e": -0.005,
            "EX_mn2_e": -0.005
        }
    },
    "5_nasal_exudate": {
        "open_all": False,
        "aa_bound": -0.8,
        "overrides": {
            "EX_glc__D_e": -0.5,
            "EX_urea_e": -5.0,      # Nasal secretions rich in urea
            "EX_pyr_e": -2.0,       # Pyruvate present in nasal fluid
            "EX_o2_e": -15.0
        }
    }
}

OVERFLOW_RXNS = ["EX_ac_e", "EX_lac__L_e", "EX_lac__D_e", "EX_for_e", "EX_etoh_e", "EX_succ_e"]

def configure_niche(model, spec):
    if spec["open_all"]:
        for rxn in model.exchanges:
            rxn.lower_bound = -10.0
    else:
        for rxn in model.exchanges:
            rxn.lower_bound = 0.0
        for rxn_id, lb in BASE_MINERALS.items():
            if rxn_id in model.reactions:
                model.reactions.get_by_id(rxn_id).lower_bound = lb
        aa_lb = spec.get("aa_bound", 0.0)
        for aa_id in COMMON_AMINO_ACIDS:
            if aa_id in model.reactions:
                model.reactions.get_by_id(aa_id).lower_bound = aa_lb

    for rxn_id, lb in spec.get("overrides", {}).items():
        if rxn_id in model.reactions:
            model.reactions.get_by_id(rxn_id).lower_bound = lb

def analyze_single_model(xml_path):
    genome_id = os.path.splitext(os.path.basename(xml_path))[0]
    try:
        model = cobra.io.read_sbml_model(xml_path)
    except Exception as e:
        return [{"genome_id": genome_id, "status": f"load_error: {e}"}]

    rows = []
    for niche_name, spec in NICHES.items():
        with model:
            configure_niche(model, spec)
            sol = model.optimize()
            if sol.status != "optimal" or sol.objective_value is None:
                wt_growth = 0.0
                overflow = {r: np.nan for r in OVERFLOW_RXNS}
                essential_ids = []
            else:
                wt_growth = float(sol.objective_value)
                overflow = {
                    r: float(sol.fluxes[r]) if r in model.reactions else np.nan
                    for r in OVERFLOW_RXNS
                }
                if wt_growth > 1e-4:
                    del_df = single_reaction_deletion(model, processes=1)
                    ess_mask = (del_df["status"] != "optimal") | (del_df["growth"] < 0.10 * wt_growth)
                    essential_ids = sorted([list(idx)[0] for idx in del_df[ess_mask].index])
                else:
                    essential_ids = []

            row = {
                "genome_id": genome_id,
                "niche": niche_name,
                "wt_growth": round(wt_growth, 6),
                "n_essential_rxns": len(essential_ids),
                "essential_rxn_list": ";".join(essential_ids)
            }
            row.update(overflow)
            rows.append(row)
    return rows

if __name__ == "__main__":
    xml_files = sorted(glob.glob(os.path.join(MODEL_DIR, "*.xml")) + glob.glob(os.path.join(MODEL_DIR, "*.sbml")))
    if not xml_files:
        print(f"ERROR: No .xml or .sbml files found in {MODEL_DIR}")
        sys.exit(1)

    print(f"Found {len(xml_files)} metabolic models. Running smoke test on first model...")
    test_res = analyze_single_model(xml_files[0])
    for r in test_res:
        print(f"  Niche={r['niche']} | Growth={r['wt_growth']} | Essential_Rxns={r['n_essential_rxns']}")

    with open(os.path.join(OUT_DIR, "host_niches_definition.json"), "w") as jf:
        json.dump(NICHES, jf, indent=2)

    print(f"Running parallel cohort screen across {len(xml_files)} genomes (n_jobs={N_JOBS})...")
    all_nested = Parallel(n_jobs=N_JOBS, verbose=5)(
        delayed(analyze_single_model)(f) for f in xml_files
    )
    flat_rows = [item for sublist in all_nested for item in sublist]
    out_df = pd.DataFrame(flat_rows)
    out_csv = os.path.join(OUT_DIR, "cohort_niche_flux_and_essentiality.csv.gz")
    out_df.to_csv(out_csv, index=False, compression="gzip")
    print(f"DONE! Saved full mechanistic matrix to: {out_csv}")
PYEOF

echo "[3/4] Starting simulation..."
python3 "$OUT_DIR/niche_flux_engine.py" "$MODEL_DIR" "$OUT_DIR" "$N_JOBS"

echo "[4/4] Pipeline complete. Outputs located in $OUT_DIR/"
