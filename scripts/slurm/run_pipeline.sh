#!/bin/bash
#SBATCH --job-name=protutil2027_all
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=protutil2027_%j.out
#SBATCH --error=protutil2027_%j.err

set -euo pipefail

WORK_DIR="${1:-"$(pwd)/Example"}"
TRANSCRIPTOME="${2:-"${WORK_DIR}/Inputs/isoforms_protFIX_domainsIDRs.gff3"}"
EXPRESSION="${3:-"${WORK_DIR}/Inputs/tappAS_DEA_Transcripts_0hrs_72hrs.tsv"}"
GENE_NAMES="${4:-"${WORK_DIR}/Inputs/geneList_tappAS_DIUtranscript_filtered_0hrs_72hrs_1838.txt"}"
CAGE="${5:-"${WORK_DIR}/Inputs/tappAS_Transcripts_filtered_0hrs_72hrs_clusterIDs.txt"}"
OUTPUT_DIR="${6:-"${WORK_DIR}/Results_ProtUtil2027"}"
CUTOFF="${7:-"0.0"}"

protiso run-all \
    -t "${TRANSCRIPTOME}" \
    -e "${EXPRESSION}" \
    -g "${GENE_NAMES}" \
    -c "${CAGE}" \
    -o "${OUTPUT_DIR}" \
    -s "${CUTOFF}"
