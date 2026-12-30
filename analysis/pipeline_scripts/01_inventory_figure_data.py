#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import warnings

warnings.filterwarnings("ignore")

PROJECT_DIR = Path.home() / "Documents" / "s_aureus_large_scale"
OUTPUT_DIR = PROJECT_DIR / "figures"
OUTPUT_FILE = OUTPUT_DIR / "figure_data_inventory.csv"

EXCLUDED_DIRS = {
    "genomes", "annotations", "bakta_db", ".git",
    "__pycache__", ".conda", "figures"
}

SUPPORTED_EXTENSIONS = {".csv", ".tsv", ".txt", ".xlsx"}

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

if not PROJECT_DIR.exists():
    raise FileNotFoundError(f"Project directory not found: {PROJECT_DIR}")

print("\n" + "=" * 75)
print("S. AUREUS 3,699-GENOME PROJECT: DATA INVENTORY")
print("=" * 75)

data_files = []

for path in PROJECT_DIR.rglob("*"):
    if not path.is_file():
        continue

    if path.suffix.lower() not in SUPPORTED_EXTENSIONS:
        continue

    relative_parts = path.relative_to(PROJECT_DIR).parts

    if any(part in EXCLUDED_DIRS for part in relative_parts[:-1]):
        continue

    if path.resolve() == OUTPUT_FILE.resolve():
        continue

    data_files.append(path)

data_files.sort()

print(f"\nFiles discovered: {len(data_files)}")

inventory = []

def inspect_table(path, separator):
    """Read a small sample while tolerating irregular text files."""
    return pd.read_csv(
        path,
        sep=separator,
        nrows=5,
        engine="python",
        on_bad_lines="skip"
    )

for i, path in enumerate(data_files, 1):

    relative_path = str(path.relative_to(PROJECT_DIR))
    extension = path.suffix.lower()
    size_mb = round(path.stat().st_size / (1024 * 1024), 3)

    print(f"\n[{i}/{len(data_files)}] {relative_path}")

    if size_mb == 0:
        inventory.append({
            "file": relative_path,
            "sheet": "",
            "extension": extension,
            "columns": "",
            "sample_rows": 0,
            "file_size_MB": size_mb,
            "status": "EMPTY FILE"
        })
        print("  Empty file")
        continue

    if extension == ".xlsx":
        try:
            excel = pd.ExcelFile(path)

            for sheet in excel.sheet_names:
                try:
                    df = pd.read_excel(path, sheet_name=sheet, nrows=5)
                    columns = ", ".join(map(str, df.columns))

                    inventory.append({
                        "file": relative_path,
                        "sheet": sheet,
                        "extension": extension,
                        "columns": columns,
                        "sample_rows": len(df),
                        "file_size_MB": size_mb,
                        "status": "OK"
                    })

                    print(f"  Sheet: {sheet}")
                    print(f"  Columns: {columns}")

                except Exception as error:
                    inventory.append({
                        "file": relative_path,
                        "sheet": sheet,
                        "extension": extension,
                        "columns": "",
                        "sample_rows": 0,
                        "file_size_MB": size_mb,
                        "status": f"READ ERROR: {error}"
                    })

        except Exception as error:
            inventory.append({
                "file": relative_path,
                "sheet": "",
                "extension": extension,
                "columns": "",
                "sample_rows": 0,
                "file_size_MB": size_mb,
                "status": f"EXCEL ERROR: {error}"
            })

        continue

    # Try likely delimiters for text-based files
    delimiters = ["\t", ",", ";", "|"] if extension in {".tsv", ".txt"} else [","]

    df = None
    used_delimiter = None
    errors = []

    for delimiter in delimiters:
        try:
            candidate = inspect_table(path, delimiter)

            if len(candidate.columns) > 1:
                df = candidate
                used_delimiter = delimiter
                break

            if df is None:
                df = candidate
                used_delimiter = delimiter

        except Exception as error:
            errors.append(str(error))

    if df is not None:
        columns = ", ".join(map(str, df.columns))

        inventory.append({
            "file": relative_path,
            "sheet": "",
            "extension": extension,
            "columns": columns,
            "sample_rows": len(df),
            "file_size_MB": size_mb,
            "status": f"OK (delimiter={repr(used_delimiter)})"
        })

        print(f"  Columns: {columns}")
        print(f"  Sample rows: {len(df)}")

    else:
        message = errors[-1] if errors else "Could not identify table format"

        inventory.append({
            "file": relative_path,
            "sheet": "",
            "extension": extension,
            "columns": "",
            "sample_rows": 0,
            "file_size_MB": size_mb,
            "status": f"UNREADABLE: {message}"
        })

        print(f"  Could not parse: {message}")

# Save inventory
result = pd.DataFrame(inventory)
result.to_csv(OUTPUT_FILE, index=False)

print("\n" + "=" * 75)
print("INVENTORY COMPLETE")
print("=" * 75)
print(f"Files discovered: {len(data_files)}")
print(f"Inventory records: {len(result)}")
print(f"Output: {OUTPUT_FILE}")

if not result.empty:
    print("\nStatus summary:")
    print(result["status"].value_counts().to_string())

    print("\nFiles requiring attention:")
    problems = result[
        result["status"].str.contains(
            "ERROR|UNREADABLE|EMPTY",
            case=False,
            na=False
        )
    ]

    if not problems.empty:
        print(problems[["file", "status"]].to_string(index=False))
    else:
        print("None")

print("=" * 75)
