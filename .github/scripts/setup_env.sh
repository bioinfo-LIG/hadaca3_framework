#!/usr/bin/env bash
# Create the conda environment of the framework from environment.yml (FRAMEWORK.md, step 2).
# The environment is recreated only when environment.yml has changed since its last creation.
# Usage: bash .github/scripts/setup_env.sh <path to conda.sh> <environment name>
set -eo pipefail

conda_sh="$1"
env_name="$2"
repo_dir="$(cd "$(dirname "$0")/../.." && pwd)"

source "$conda_sh"

hash=$(sha256sum "$repo_dir/environment.yml" | cut -d' ' -f1)
prefix=$(conda env list | awk -v n="$env_name" '$1 == n {print $NF}')
stamp="$prefix/.environment_yml_sha256"

if [ -n "$prefix" ] && [ -f "$stamp" ] && [ "$(cat "$stamp")" = "$hash" ]; then
  echo "Environment $env_name is up to date with environment.yml"
else
  echo "Creating environment $env_name from environment.yml"
  conda env remove -y -n "$env_name" || true
  conda env create -n "$env_name" -f "$repo_dir/environment.yml"
  conda activate "$env_name"
  Rscript -e 'install.packages("https://cran.r-project.org/src/contrib/Archive/coda.base/coda.base_0.5.5.tar.gz", repos = NULL, type = "source")'
  Rscript -e 'library(coda.base)'
  echo "$hash" > "$CONDA_PREFIX/.environment_yml_sha256"
fi
