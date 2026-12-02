#!/bin/bash

# ==================================================
# 1. Setup
# ==================================================

SCRIPT=$(realpath -s "$0")
SCRIPTPATH=$(dirname "$SCRIPT")

source "$SCRIPTPATH/config_pipeline" || exit 1


# ==================================================
# 2. Help message
# ==================================================

show_usage() {
    cat <<'EOF'
POEM - Function Prediction

Usage:
  ./poem -s function-prediction -o <poem_results_dir>
      [-gf <proteins.faa>] [--annotator <name>]

Arguments:
  -o <directory>      Root directory for POEM pipeline results
  -gf <file>          Protein sequences in FASTA format (optional)
  --annotator <name>  Functional annotation tool
                      Supported: diamond, mmseqs2
                      Default: diamond
  -h, --help          Show this help message

If you omit -gf, POEM uses the proteins from gene prediction under
the same results directory:
  <poem_results_dir>/gene_prediction_output/protein.translations.faa

Output:
  <poem_results_dir>/function_prediction_output/cog_reference.tsv

Examples:
  ./poem -s function-prediction -o poem_stage_test
  ./poem -s function-prediction -o poem_stage_test --annotator mmseqs2
EOF
}


# ==================================================
# 3. Initialize variables
# ==================================================

gene_file=""
output_folder=""
annotator="diamond"


# ==================================================
# 4. Parse command-line arguments
# ==================================================

while [[ $# -gt 0 ]]; do

    case "$1" in

        -gf|-o|--annotator)
            if [ $# -lt 2 ] || [[ "$2" == -* ]]; then
                echo "Error: Missing value for $1"
                exit 1
            fi

            case "$1" in
                -gf) gene_file="$2" ;;
                -o) output_folder="$2" ;;
                --annotator) annotator="$2" ;;
            esac

            shift 2
            ;;

        -h|--help)
            show_usage
            exit 0
            ;;

        *)
            echo "Error: Unknown argument '$1'"
            show_usage
            exit 1
            ;;

    esac

done


# ==================================================
# 5. Validate inputs
# ==================================================

if [ -z "$gene_file" ]; then
    echo "Error: Predicted protein FASTA file is required (-gf)."
    exit 1
fi

if [ ! -s "$gene_file" ]; then
    echo "Error: Protein FASTA file not found or empty:"
    echo "  $gene_file"
    exit 1
fi

if [ -z "$output_folder" ]; then
    echo "Error: Output directory is required (-o)."
    exit 1
fi

# Validate functional annotation tool
case "$annotator" in

    diamond)
        if ! command -v diamond &> /dev/null; then
            echo "Error: DIAMOND is not installed."
            exit 1
        fi
        ;;

    mmseqs2)
        if ! command -v mmseqs &> /dev/null; then
            echo "Error: MMseqs2 is not installed."
            exit 1
        fi
        ;;

    *)
        echo "Error: Unsupported annotation tool '$annotator'."
        echo "Supported tools: diamond, mmseqs2"
        exit 1
        ;;

esac

# Reference COG sequences
cog_file="${cog_path}/cog-20.fa"

if [ ! -s "$cog_file" ]; then
    echo "Error: COG reference FASTA file not found or empty:"
    echo "  $cog_file"
    exit 1
fi


# ==================================================
# 6. Prepare output directory
# ==================================================

# Remove previous function prediction results
if [ -d "$output_folder" ]; then
    echo "Removing previous function prediction results..."
    rm -rf -- "$output_folder" || exit 1
fi

mkdir -p "$output_folder" || exit 1

cog_output="${output_folder}/cog_reference.tsv"
log_file="${output_folder}/function_prediction.log"

echo ""
echo "POEM - Starting COG function prediction"
echo "Annotation tool: $annotator"
echo "Input proteins: $gene_file"
echo "COG reference: $cog_file"
echo "Output directory: $output_folder"
echo "Log file: $log_file"
echo ""


# ==================================================
# 7. Run functional annotation using DIAMOND
# ==================================================

if [ "$annotator" = "diamond" ]; then

    echo "[1/2] Building the DIAMOND COG reference database."

    diamond makedb \
        --in "$cog_file" \
        -d "$output_folder/cog_db" \
        > "$log_file" 2>&1 || {
            echo "Error: DIAMOND database creation failed." >&2
            echo "See log file: $log_file" >&2
            exit 1
        }

    echo "[2/2] Running DIAMOND BLASTP."

    diamond blastp \
        -d "$output_folder/cog_db" \
        -q "$gene_file" \
        -o "$cog_output" \
        "$diamond_sensitivity" \
        >> "$log_file" 2>&1 || {
            echo "Error: DIAMOND BLASTP failed." >&2
            echo "See log file: $log_file" >&2
            exit 1
        }

fi


# ==================================================
# 8. Run functional annotation using MMseqs2
# ==================================================

if [ "$annotator" = "mmseqs2" ]; then

    echo "Running MMseqs2 protein sequence search."

    mmseqs easy-search \
        "$gene_file" \
        "$cog_file" \
        "$cog_output" \
        "$output_folder/mmseqs_tmp" \
        -s "$mmseqs_sensitivity" \
        -e 1e-3 \
        -a \
        --format-output "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits" \
        --remove-tmp-files 0 \
        > "$log_file" 2>&1 || {
            echo "Error: MMseqs2 search failed." >&2
            echo "See log file: $log_file" >&2
            exit 1
        }

    # Remove temporary files after successful execution
    rm -rf -- "$output_folder/mmseqs_tmp" >> "$log_file" 2>&1 || {
        echo "Warning: Unable to remove MMseqs2 temporary files." >&2
    }

fi


# ==================================================
# 9. Validate output
# ==================================================

if [ ! -f "$cog_output" ]; then
    echo "Error: COG alignment output file was not generated."
    exit 1
fi

echo ""
echo "Function prediction completed successfully."
echo "Annotation tool: $annotator"
echo "COG alignment results: $cog_output"
echo "Log file: $log_file"