#!/usr/bin/env python3
"""Collect reaction names from all CarveMe SBML models.

The reaction-presence matrix uses `meta_R_*` identifiers while the SBML
models use `R_*` identifiers. This script maps the union of model reaction
names onto that prefix so the significant reaction sets can be grouped by
reaction-name keywords.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import xml.etree.ElementTree as ET

import pandas as pd

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
MODELS = ROOT / "results" / "metabolic_models"
OUT = ROOT / "results" / "reaction_names_from_models.tsv"


def parse_model(path):
    names = {}
    try:
        root = ET.parse(path).getroot()
    except Exception:
        return names
    for element in root.iter():
        if element.tag.endswith("reaction"):
            rid = element.get("id")
            name = element.get("name")
            if rid and name:
                names[rid] = name
    return names


def main():
    files = sorted(MODELS.glob("*.xml"))
    print("models", len(files), flush=True)
    all_names = {}
    with ProcessPoolExecutor(max_workers=16) as pool:
        for i, names in enumerate(pool.map(parse_model, files, chunksize=20)):
            for rid, name in names.items():
                all_names.setdefault(rid, name)
            if i % 250 == 0:
                print("parsed", i, "names", len(all_names), flush=True)

    rows = []
    for rid, name in all_names.items():
        meta_id = "meta_" + rid if rid.startswith("R_") else "meta_R_" + rid
        rows.append({"reaction": meta_id, "model_reaction_id": rid,
                     "reaction_name": name})
    df = pd.DataFrame(rows).drop_duplicates("reaction")
    df.to_csv(OUT, sep="\t", index=False)
    print("saved", OUT, len(df), flush=True)


if __name__ == "__main__":
    main()
