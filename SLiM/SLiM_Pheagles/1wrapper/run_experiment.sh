#!/bin/bash

# ============================================================
# MASTER SLiM EXPERIMENT WRAPPER
# Runs multiple values of ONE parameter and compares them together.
#
# Example:
# ./run_experiment.sh -p SD -v 10,20,30 -n 20 -l "Dispersal Distance"
#
# Output:
# EXPERIMENTS/SD_Comparison/
#   SD_10/
#   SD_20/
#   SD_30/
#   consolidated_results.csv
#   summary_results_by_generation.csv
#   visualizations/
# ============================================================

set -u

# ------------------------------------------------------------
# 1. DEFAULT SETTINGS
# ------------------------------------------------------------

SLIM="/usr/local/bin/slim"
MODEL="/Users/alex/Desktop/SLiMEagle/1wrapper/FinalModel.slim"
BASE_OUT="/Users/alex/Desktop/SLiMEagle/EXPERIMENTS"
CONSOLIDATE_SCRIPT="/Users/alex/Desktop/SLiMEagle/1wrapper/consolidate_results.sh"
R_SCRIPT="/Users/alex/Desktop/SLiMEagle/1wrapper/visualize_results.R"
R_EXECUTABLE="/Library/Frameworks/R.framework/Resources/bin/Rscript"

NREPS=20
SEED_START=100000
PARAM=""
VALUE_LIST=""
LABEL=""

# ------------------------------------------------------------
# 2. READ COMMAND-LINE FLAGS
# ------------------------------------------------------------

while getopts "p:v:n:l:m:o:s:" OPTION; do
    case "$OPTION" in
        p) PARAM="$OPTARG" ;;
        v) VALUE_LIST="$OPTARG" ;;
        n) NREPS="$OPTARG" ;;
        l) LABEL="$OPTARG" ;;
        m) MODEL="$OPTARG" ;;
        o) BASE_OUT="$OPTARG" ;;
        s) SEED_START="$OPTARG" ;;
        *) echo "Invalid option."; exit 1 ;;
    esac
done

# ------------------------------------------------------------
# 3. CHECK INPUTS
# ------------------------------------------------------------

if [ -z "$PARAM" ] || [ -z "$VALUE_LIST" ] || [ -z "$LABEL" ]; then
    echo 'Usage: ./run_experiment.sh -p SD -v 10,20,30 -n 20 -l "Dispersal Distance"'
    exit 1
fi

if ! [[ "$NREPS" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: Number of replicates must be a positive integer."
    exit 1
fi

if ! [[ "$SEED_START" =~ ^[0-9]+$ ]]; then
    echo "ERROR: Starting seed must be a non-negative integer."
    exit 1
fi

for REQUIRED in "$SLIM" "$MODEL" "$CONSOLIDATE_SCRIPT" "$R_SCRIPT"; do
    if [ ! -e "$REQUIRED" ]; then
        echo "ERROR: Required file not found: $REQUIRED"
        exit 1
    fi
done

if [ ! -x "$SLIM" ]; then
    echo "ERROR: SLiM executable is not executable: $SLIM"
    exit 1
fi

if [ ! -x "$R_EXECUTABLE" ]; then
    if command -v Rscript >/dev/null 2>&1; then
        R_EXECUTABLE="$(command -v Rscript)"
    else
        echo "ERROR: Rscript executable not found."
        exit 1
    fi
fi

# ------------------------------------------------------------
# 4. SPLIT AND VALIDATE VALUES
# ------------------------------------------------------------

IFS=',' read -r -a VALUES <<< "$VALUE_LIST"
CLEAN_VALUES=()

for VALUE in "${VALUES[@]}"; do
    VALUE="$(echo "$VALUE" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')"
    if [ -z "$VALUE" ]; then
        echo "ERROR: Empty value detected in -v list."
        exit 1
    fi
    CLEAN_VALUES+=("$VALUE")
done

NVALUE=${#CLEAN_VALUES[@]}
if [ "$NVALUE" -eq 0 ]; then
    echo "ERROR: No parameter values supplied."
    exit 1
fi

# Reject duplicate values because they would map to the same treatment folder.
for ((i=0; i<NVALUE; i++)); do
    for ((j=i+1; j<NVALUE; j++)); do
        if [ "${CLEAN_VALUES[$i]}" = "${CLEAN_VALUES[$j]}" ]; then
            echo "ERROR: Duplicate parameter value: ${CLEAN_VALUES[$i]}"
            exit 1
        fi
    done
done

# One parent folder contains every value in this experiment.
EXPERIMENT_DIR="${BASE_OUT}/${PARAM}_Comparison"

if [ -e "$EXPERIMENT_DIR" ] && [ -n "$(ls -A "$EXPERIMENT_DIR" 2>/dev/null)" ]; then
    echo "ERROR: Experiment directory already contains files:"
    echo "$EXPERIMENT_DIR"
    echo "Move/rename it, or choose another base directory with -o."
    exit 1
fi

mkdir -p "$EXPERIMENT_DIR" "$EXPERIMENT_DIR/logs"

# ------------------------------------------------------------
# 5. DISPLAY SETTINGS
# ------------------------------------------------------------

echo ""
echo "================================================"
echo "SLiM MULTI-VALUE COMPARISON EXPERIMENT"
echo "================================================"
echo "Parameter: $PARAM"
echo "Values: ${CLEAN_VALUES[*]}"
echo "Treatments: $NVALUE"
echo "Replicates per treatment: $NREPS"
echo "Total planned SLiM runs: $((NVALUE * NREPS))"
echo "Visualization label: $LABEL"
echo "Experiment folder: $EXPERIMENT_DIR"

# ------------------------------------------------------------
# 6. RUN EACH VALUE
# ------------------------------------------------------------

TOTAL_SUCCESS=0
TOTAL_FAILED=0
TREATMENT_ERRORS=0

for VALUE in "${CLEAN_VALUES[@]}"; do

    SAFE_VALUE="$(echo "$VALUE" | tr '/' '_' | tr ' ' '_')"
    TREATMENT_NAME="${PARAM}_${SAFE_VALUE}"
    OUT_DIR="${EXPERIMENT_DIR}/${TREATMENT_NAME}"
    MODIFIED_MODEL="${OUT_DIR}/modified_model.slim"

    mkdir -p "$OUT_DIR"

    echo ""
    echo "================================================"
    echo "TREATMENT: $PARAM = $VALUE"
    echo "Output: $OUT_DIR"
    echo "================================================"

    # Modify exactly one parameter constant and the output directory.
    python3 - "$MODEL" "$MODIFIED_MODEL" "$PARAM" "$VALUE" "$OUT_DIR" <<'PY'
import sys, re, json

source, destination, parameter, value, output_dir = sys.argv[1:]

with open(source, "r") as f:
    model = f.read()

parameter_pattern = (
    r'defineConstant\s*\(\s*"'
    + re.escape(parameter)
    + r'"\s*,\s*[^;]*\)\s*;'
)
matches = list(re.finditer(parameter_pattern, model))

if len(matches) != 1:
    print(
        f'ERROR: Expected exactly one defineConstant("{parameter}", ...); '
        f"but found {len(matches)}."
    )
    sys.exit(1)

replacement = f'defineConstant("{parameter}", {value});'
model = re.sub(
    parameter_pattern,
    lambda match: replacement,
    model,
    count=1
)

out_pref_pattern = (
    r'defineConstant\s*\(\s*"outPref_in"\s*,\s*"[^"]*"\s*\)\s*;'
)
out_pref_matches = list(re.finditer(out_pref_pattern, model))

if len(out_pref_matches) != 1:
    print(
        'ERROR: Expected exactly one '
        'defineConstant("outPref_in", "...");'
    )
    sys.exit(1)

new_out_pref = output_dir.rstrip("/") + "/"
out_pref_replacement = (
    'defineConstant("outPref_in", '
    + json.dumps(new_out_pref)
    + ');'
)
model = re.sub(
    out_pref_pattern,
    lambda match: out_pref_replacement,
    model,
    count=1
)

with open(destination, "w") as f:
    f.write(model)

print(f"Modified {parameter} = {value}")
print(f"Output prefix: {new_out_pref}")
print(f"Saved model: {destination}")
PY

    if [ $? -ne 0 ]; then
        echo "ERROR: Model modification failed for $PARAM = $VALUE"
        TREATMENT_ERRORS=$((TREATMENT_ERRORS + 1))
        continue
    fi

    TREATMENT_SUCCESS=0
    TREATMENT_FAILED=0

    for REP in $(seq 1 "$NREPS"); do
        SEED=$((SEED_START + REP))
        LOG="$EXPERIMENT_DIR/logs/${TREATMENT_NAME}_rep${REP}_seed${SEED}.log"

        echo "Running $PARAM=$VALUE | replicate $REP/$NREPS | seed $SEED"

        "$SLIM" -s "$SEED" "$MODIFIED_MODEL" > "$LOG" 2>&1
        STATUS=$?

        if [ "$STATUS" -eq 0 ]; then
            TREATMENT_SUCCESS=$((TREATMENT_SUCCESS + 1))
            TOTAL_SUCCESS=$((TOTAL_SUCCESS + 1))
        else
            echo "FAILED: $TREATMENT_NAME replicate $REP (see $LOG)"
            TREATMENT_FAILED=$((TREATMENT_FAILED + 1))
            TOTAL_FAILED=$((TOTAL_FAILED + 1))
        fi
    done

    echo "Finished $TREATMENT_NAME: $TREATMENT_SUCCESS successful, $TREATMENT_FAILED failed."
done

# ------------------------------------------------------------
# 7. CONSOLIDATE ALL VALUES INTO ONE CSV
# ------------------------------------------------------------

echo ""
echo "================================================"
echo "CONSOLIDATING ALL PARAMETER VALUES"
echo "================================================"

VALUE_ARGS=("${CLEAN_VALUES[@]}")

if ! bash "$CONSOLIDATE_SCRIPT" \
    "$EXPERIMENT_DIR" "$NREPS" "$SEED_START" "$PARAM" "${VALUE_ARGS[@]}"; then
    echo "ERROR: Combined consolidation failed."
    exit 1
fi

# ------------------------------------------------------------
# 8. GENERATE COMPARISON PLOTS
# ------------------------------------------------------------

echo ""
echo "Generating plots comparing all values..."

if ! "$R_EXECUTABLE" "$R_SCRIPT" \
    "$EXPERIMENT_DIR" "$PARAM" "$LABEL"; then
    echo "ERROR: Combined visualization failed."
    exit 1
fi

# ------------------------------------------------------------
# 9. FINAL SUMMARY
# ------------------------------------------------------------

echo ""
echo "================================================"
echo "ALL EXPERIMENTS FINISHED"
echo "================================================"
echo "Parameter: $PARAM"
echo "Values: ${CLEAN_VALUES[*]}"
echo "Total successful replicates: $TOTAL_SUCCESS"
echo "Total failed replicates: $TOTAL_FAILED"
echo "Treatment/model errors: $TREATMENT_ERRORS"
echo "Combined results and plots:"
echo "$EXPERIMENT_DIR"
echo "================================================"
