#!/bin/bash

# ============================================================
# CONSOLIDATE ALL PARAMETER VALUES INTO ONE CSV
#
# Usage:
# bash consolidate_results.sh EXPERIMENT_DIR NREPS SEED_START PARAM VALUE1 VALUE2 ...
# ============================================================

set -e

if [ "$#" -lt 5 ]; then
    echo "Usage: bash consolidate_results.sh EXPERIMENT_DIR NREPS SEED_START PARAM VALUE1 VALUE2 ..."
    exit 1
fi

EXPERIMENT_DIR="$1"
NREPS="$2"
SEED_START="$3"
PARAM="$4"
shift 4
VALUES=("$@")

OUTPUT="$EXPERIMENT_DIR/consolidated_results.csv"

python3 - "$EXPERIMENT_DIR" "$NREPS" "$SEED_START" "$PARAM" "$OUTPUT" "${VALUES[@]}" <<'PY'
import sys, re, csv, os

experiment_dir = sys.argv[1]
nreps = int(sys.argv[2])
seed_start = int(sys.argv[3])
parameter_name = sys.argv[4]
output = sys.argv[5]
values = sys.argv[6:]

columns = [
    "ParameterName", "ParameterValue", "Seed",
    "x", "y1", "y2", "y3", "y4", "y5", "y6",
    "y7", "y8", "y9", "y10", "y11", "y12"
]

r_variables = {
    "x": "x", "y1": "y", "y2": "y2", "y3": "y3",
    "y4": "y4", "y5": "y5", "y6": "y6", "y7": "y7",
    "y8": "y8", "y9": "y9", "y10": "y10", "y11": "y11",
    "y12": "y12"
}

all_rows = []
successful = 0
missing = 0
invalid = 0

for value in values:
    safe_value = value.replace("/", "_").replace(" ", "_")
    treatment_name = f"{parameter_name}_{safe_value}"
    treatment_dir = os.path.join(experiment_dir, treatment_name)

    print(f"\nProcessing treatment {parameter_name} = {value}")

    for rep in range(1, nreps + 1):
        seed = seed_start + rep
        r_file = os.path.join(
            treatment_dir,
            f"result_seed{seed}_livePlots.R"
        )

        print(f"  Replicate {rep}/{nreps}, seed {seed}")

        if not os.path.isfile(r_file):
            print(f"  WARNING: Missing file: {r_file}")
            missing += 1
            continue

        with open(r_file, "r") as f:
            content = f.read()

        vectors = {}
        valid = True

        for csv_name, r_name in r_variables.items():
            pattern = (
                r"^\s*" + re.escape(r_name)
                + r"\s*<-\s*c\s*\((.*?)\)"
            )
            matches = re.findall(
                pattern, content,
                flags=re.MULTILINE | re.DOTALL
            )

            if len(matches) != 1:
                print(f"  ERROR: Could not uniquely extract {r_name}.")
                valid = False
                break

            raw_values = matches[0].strip()
            vectors[csv_name] = (
                [] if raw_values == ""
                else [item.strip() for item in raw_values.split(",")]
            )

        if not valid:
            invalid += 1
            continue

        lengths = {name: len(vals) for name, vals in vectors.items()}
        if len(set(lengths.values())) != 1 or len(vectors["x"]) == 0:
            print(f"  ERROR: Invalid vector lengths: {lengths}")
            invalid += 1
            continue

        for i in range(len(vectors["x"])):
            row = [parameter_name, value, seed]
            row.extend(vectors[column][i] for column in columns[3:])
            all_rows.append(row)

        successful += 1

with open(output, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(columns)
    writer.writerows(all_rows)

print("\n==========================================")
print("COMBINED CONSOLIDATION COMPLETE")
print("==========================================")
print(f"Successful replicate files: {successful}")
print(f"Missing replicate files: {missing}")
print(f"Invalid replicate files: {invalid}")
print(f"Total rows: {len(all_rows)}")
print(f"Saved to: {output}")

if successful == 0:
    sys.exit(1)
PY

echo ""
echo "Combined consolidation script finished."
