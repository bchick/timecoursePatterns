#!/usr/bin/env bash
# From the repository root, in the default Pixi environment on Linux.
set -uo pipefail
dest="${1:?Supply an empty benchmark directory}"
manifest="$(pwd)/benchmarks/investigations/sources.sha256"
mkdir -p "$dest" || exit 1
cd "$dest" || exit 1
mkdir lib || exit 1
bioc=https://bioconductor.posit.co/packages/3.20
cran=https://cloud.r-project.org/src/contrib
geo=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266991/suppl
while read -r hash file; do
    case "$file" in
        GSE*) base=$geo ;;
        fission_*) base=$bioc/data/experiment/src/contrib ;;
        class_*|proxy_*|e1071_*|reshape2_*) base=$cran ;;
        *) base=$bioc/bioc/src/contrib ;;
    esac
    if ! curl -L --fail -sS --retry 2 "$base/$file" -o "$file"; then
        [[ "$base" == "$cran" ]] || exit 1
        curl -L --fail -sS "$cran/Archive/${file%%_*}/$file" -o "$file" || exit 1
    fi
    printf '%s  %s\n' "$hash" "$file" | sha256sum --check - || exit 1
done < "$manifest"
R CMD INSTALL -l "$PWD/lib" class_*.tar.gz proxy_*.tar.gz e1071_*.tar.gz \
  reshape2_*.tar.gz DynDoc_*.tar.gz widgetTools_*.tar.gz tkWidgets_*.tar.gz \
  Mfuzz_*.tar.gz TCseq_*.tar.gz fission_*.tar.gz
