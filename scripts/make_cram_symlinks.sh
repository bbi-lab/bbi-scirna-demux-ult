#!/bin/bash

#
# Make symlinks to trimmed Ultima CRAM files.
#
# Notes:
#   o  the trimmed Ultima CRAM file name format may vary
#      run-to-run
#   o  the bbi-scirna-demux-ult pipeline expects that input
#      CRAM files have a standard name
#   o  this script makes symlinks with the standard names
#   o  this script links wafer numbers to the equivalence
#      of lane numbers, which are required by this pipeline.
#   o  the CRAM files from each wafer is assigned a distinct
#      lane number starting with 001 and increasing
#      by one.
#   o  note that each wafer must have distinct p5 indices;
#      that is, no two wafers can have the same p5 indices.
#   o  trimmed CRAM files have names like
#
#        441449-R100C_GEX_hash_oligo-Z0001-CAGCTCGAATGCGAT.trim.cram
#        ^      ^                    ^
#        wafer  experiment           P5
#        id     id                   index
#
#   o  symlink name format
#
#        symlink-001-Z0001.trim.cram
#                ^   ^
#              lane  P5
#              id    id
#
#   o  edit and run this script once for each wafer in the
#      data set, using the same out_dir each time and a
#      different lane_id for each wafer
#   o  set lane_id, in_dir, cram_glob, and out_dir as needed
#   o  set params.ultima_cram_dir in experiment.config to out_dir
#   o  the script can be re-run safely; it replaces existing
#      symlinks with the same names
#
# Note: Claude Opus 5.5 generated this script. I have not
#       checked it on a data set.
#

set -euo pipefail
shopt -s nullglob

lane_id="001"
in_dir="/net/our_lab/vol1/bbi_raw_data/seq/nobackup/NVUS2024101701-32.trim/R100/raw/441389"
cram_glob="441389-R100E_GEX_hash_oligo-*.trim.cram"
out_dir="/path/to/R100/cram_symlinks"

if [[ ! "${lane_id}" =~ ^[0-9]{3}$ ]]; then
  echo "Error: lane_id must be 3 digits: '${lane_id}'" >&2
  exit 1
fi

if [[ ! -d "${in_dir}" ]]; then
  echo "Error: in_dir is not a directory: ${in_dir}" >&2
  exit 1
fi

crams=( "${in_dir}"/${cram_glob} )
if (( ${#crams[@]} == 0 )); then
  echo "Error: no files match ${in_dir}/${cram_glob}" >&2
  exit 1
fi

mkdir -p "${out_dir}"

declare -A seen
for cram in "${crams[@]}"
do
  filename=$(basename "${cram}")
  if [[ ! "${filename}" =~ -(Z[0-9]{4})-[^/]*\.trim\.cram$ ]]; then
    echo "Error: no P5 id (Z####) found in file name: ${filename}" >&2
    exit 1
  fi
  p5_id="${BASH_REMATCH[1]}"
  if [[ -n "${seen[${p5_id}]:-}" ]]; then
    echo "Error: P5 id ${p5_id} occurs in two files:" >&2
    echo "  ${seen[${p5_id}]}" >&2
    echo "  ${filename}" >&2
    exit 1
  fi
  seen[${p5_id}]="${filename}"
  ln -sfn "${cram}" "${out_dir}/symlink-${lane_id}-${p5_id}.trim.cram"
done

echo "Made ${#crams[@]} symlinks for lane ${lane_id} in ${out_dir}"
