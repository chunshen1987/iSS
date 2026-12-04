#!/usr/bin/env bash
# Download the 4D HRG EoS and delta f tables (format version 3) from Zenodo
# and install them into iSS_tables/:
#   iSS_tables/EOS_tables/HRG4D-<list>.bin
#   iSS_tables/deltaf_tables/<folder>/HRG4D_{CE,22mom}_deltafCoeff.bin
# Record: https://zenodo.org/records/24848098
#
# Usage: iSS_tables/download_HRG4D_tables.sh [target_dir]
#        (default: the directory holding this script, iSS_tables/)

set -euo pipefail

RECORD_ID=24848098
TARBALL=HRG4D.tar.gz
URL="https://zenodo.org/records/${RECORD_ID}/files/${TARBALL}?download=1"
MD5_EXPECTED=921880a5ccff369c0b031e9c5af981ff

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
target="${1:-${script_dir}}"
if [ ! -d "${target}" ]; then
    echo "Error: target directory ${target} does not exist." >&2
    exit 1
fi
target="$(cd "${target}" && pwd)"

tmpdir="$(mktemp -d "${TMPDIR:-/tmp}/HRG4D.XXXXXX")"
trap 'rm -rf "${tmpdir}"' EXIT

md5_of() {
    if command -v md5sum > /dev/null 2>&1; then
        md5sum "$1" | awk '{print $1}'
    else
        md5 -q "$1"
    fi
}

echo "Downloading ${TARBALL} (~170 MB) from Zenodo record ${RECORD_ID} ..."
if command -v curl > /dev/null 2>&1; then
    curl -fL --retry 3 -o "${tmpdir}/${TARBALL}" "${URL}"
elif command -v wget > /dev/null 2>&1; then
    wget -O "${tmpdir}/${TARBALL}" "${URL}"
else
    echo "Error: neither curl nor wget is available." >&2
    exit 1
fi

md5_got="$(md5_of "${tmpdir}/${TARBALL}")"
if [ "${md5_got}" != "${MD5_EXPECTED}" ]; then
    echo "Error: MD5 checksum mismatch (got ${md5_got}," \
         "expected ${MD5_EXPECTED})." >&2
    exit 1
fi
echo "Checksum OK."

tar -xzf "${tmpdir}/${TARBALL}" -C "${tmpdir}"
src="${tmpdir}/HRG4D"

# Only the .bin tables are installed; the archive's pdg-*.dat files are the
# hadron lists the tables were made from, not iSS's decay tables.
n=0
while IFS= read -r f; do
    rel="${f#"${src}"/}"
    mkdir -p "${target}/$(dirname "${rel}")"
    cp "${f}" "${target}/${rel}"
    echo "  installed ${rel}"
    n=$((n + 1))
done < <(find "${src}/EOS_tables" "${src}/deltaf_tables" -type f -name '*.bin' | sort)

echo "Installed ${n} tables into ${target}."
