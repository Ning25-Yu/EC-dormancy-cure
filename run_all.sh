#!/usr/bin/env bash
# Run all steps in order. Each step writes a log to the results folder.
#   bash run_all.sh            all steps
#   bash run_all.sh 03 11      steps whose names start with 03 or 11

set -euo pipefail
cd "$(dirname "$0")/code"

steps=(
  01_prepare_data
  02_base_model_and_roles
  03_prediction_benchmark
  04_clinical_outputs
  05_simulation_verification
  06_role_assignment_simulation
  07_theta_profile
  08_bioinformatics_context
  09_first_order_model
  10_second_order_model
  11_figures_statistics
  12_figures_mathematics
)

logdir="$(Rscript -e 'source("paths.R"); cat(file.path("..", DIR_RESULTS))')"
mkdir -p "$logdir"

for step in "${steps[@]}"; do
  if [ "$#" -gt 0 ]; then
    wanted=0
    for prefix in "$@"; do
      [[ "$step" == "$prefix"* ]] && wanted=1
    done
    [ "$wanted" -eq 1 ] || continue
  fi
  echo "=== $step  $(date +%T)"
  if ! Rscript "$step.R" > "$logdir/log_$step.txt" 2>&1; then
    echo "FAILED: $step (see $logdir/log_$step.txt)"
    exit 1
  fi
done
echo "All steps finished."
