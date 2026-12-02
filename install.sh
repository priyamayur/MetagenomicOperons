#!/bin/bash

set -e

# ==================================================
# 1. Setup
# ==================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# Check if Conda is installed
if ! command -v conda &> /dev/null; then
    echo "Error: Conda is not installed."
    exit 1
fi

# Initialize Conda
eval "$(conda shell.bash hook)"

# ==================================================
# 2. Create Conda environment and install dependencies
# ==================================================

echo "Creating POEM Conda environment..."

conda create -y -n poem_env \
    --override-channels \
    --strict-channel-priority \
    -c conda-forge \
    -c bioconda \
    python=3.12 \
    megahit spades idba prodigal cd-hit \
    blast diamond mmseqs2 biopython quast \
    pandas scikit-learn=1.6.1 tqdm numba \
    leidenalg matplotlib python-igraph \
    networkx dash_cytoscape wget

conda activate poem_env

# ==================================================
# 3. Download COG2020 database
# ==================================================

source config

echo "Downloading COG2020 database..."

mkdir -p "$cog_path"

if [ -z "$(ls -A "$cog_path")" ]; then
    echo "Downloading COG2020 files..."
    wget -c 'ftp://ftp.ncbi.nih.gov/pub/COG/COG2020/data/*20*' \
        -P "$cog_path"

    gunzip "$cog_path/cog-20.fa.gz"
else
    echo "COG directory is not empty. Skipping download."
fi

# ==================================================
# Set executable permissions
# ==================================================

echo "Setting executable permissions for POEM scripts..."

chmod +x poem
find . -type f -name "*.sh" -exec chmod +x {} +
# ==================================================
# 4. Complete installation
# ==================================================

conda deactivate

echo "POEM installation completed successfully."
echo "Activate the environment using:"
echo "conda activate poem_env"