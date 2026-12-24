#!/usr/bin/env bash
set -euo pipefail

VERSION="2.17.0+"
ARCHIVE="ncbi-blast-${VERSION}-x64-linux.tar.gz"
BASE_URL="https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0"

INSTALL_ROOT="${HOME}/.local/ncbi-blast-${VERSION}"
DOWNLOAD_DIR="${HOME}/.cache/ncbi-blast"

EXPECTED_MD5="bdec166721de3b55f90a3badc83538e8"

mkdir -p "$DOWNLOAD_DIR" "$(dirname "$INSTALL_ROOT")"

if [[ "$(uname -s)" != "Linux" || "$(uname -m)" != "x86_64" ]]; then
    echo "ERROR: This installer requires Linux x86_64."
    exit 1
fi

if [[ ! -x "${INSTALL_ROOT}/bin/dustmasker" || ! -x "${INSTALL_ROOT}/bin/blastn" ]]; then
    cd "$DOWNLOAD_DIR"

    echo "Downloading NCBI BLAST+ ${VERSION}..."

    curl -fL --retry 3 \
        "${BASE_URL}/${ARCHIVE}" \
        -o "$ARCHIVE"

    echo "$EXPECTED_MD5  $ARCHIVE" | md5sum --check -

    echo "Extracting BLAST+..."

    tar -xzf "$ARCHIVE" -C "$DOWNLOAD_DIR"

    rm -rf "$INSTALL_ROOT"

    mv "${DOWNLOAD_DIR}/ncbi-blast-${VERSION}" "$INSTALL_ROOT"
fi

export PATH="${INSTALL_ROOT}/bin:${PATH}"

dustmasker -version
blastn -version

echo "NCBI BLAST+ ${VERSION} installation successful."
