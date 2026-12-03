#!/usr/bin/env bash
set -euo pipefail

# Discover the base environment instead of assuming its location.
PREFIX="$(conda info --base)"
dir="${PREFIX}/share/KEGGCharter"

mkdir -p "${dir}" "${PREFIX}/bin"

cp KEGGCharter/*.py \
   KEGGCharter/resources/*.txt \
   KEGGCharter/resources/*.tsv \
   "${dir}/"

chmod +x "${dir}/keggcharter.py"

# -f allows the installation script to replace an existing link.
ln -sf "${dir}/keggcharter.py" "${PREFIX}/bin/keggcharter"

# Fail during installation if the installed command cannot execute.
keggcharter --version