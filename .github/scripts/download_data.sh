#!/usr/bin/env bash
# Download the datasets of the article from Zenodo (FRAMEWORK.md, step 3) into the given folder.
# Files already present are skipped.
# Usage: bash .github/scripts/download_data.sh <data folder>
set -euo pipefail

data_dir="$1"
url="https://zenodo.org/records/24986319/files"
mkdir -p "$data_dir"

files="ref.h5"
for ds in invitro insilicopseudobulk insilicodirichletNoDep insilicodirichletNoDep4CTsource \
          insilicodirichletNoDep6CTsource insilicodirichletEMFA insilicodirichletEMFAImmuneLowProp \
          insilicodirichletCopule invivo; do
  for k in 1 2; do
    for type in mixes groundtruth; do
      files="$files ${type}${k}_${ds}_pdac.h5"
    done
  done
done

for f in $files; do
  if [ -s "$data_dir/$f" ]; then
    echo "Skipping $f (already present)"
  else
    echo "Downloading $f"
    curl -fL --retry 3 -o "$data_dir/$f" "$url/$f?download=1"
  fi
done
