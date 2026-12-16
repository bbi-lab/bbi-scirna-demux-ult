#!/usr/bin/env python3

import sys
import os
import json
import argparse
import re

#
# Program version string.
#
program_version = '0.1.1'

#
# Make a JSON file for running the cram2bam
# conversion process.
#

#
# Read samplesheet json file.
#
def read_json(filename):
  with open(filename, 'r') as fh:
    json_data = json.load(fh)
  return(json_data)


#
# Convert column-wise index to plate and well indices.
# The input well index starts with 1. The output values
# (iplate, irow, and icol) start with 0; that is iplate 0
# is plate 1, irow 0 is row A and icol 0 is column 1.
#
def index2well_by_col(iwell_index):
  jcol = int((iwell_index-1) / 8)
  irow = (iwell_index-1) - (jcol * 8)
  iplate = int(jcol / 12)
  icol = jcol - iplate * 12
  return(iplate, irow, icol)


#
# Expand index list.
# Example: 1-4,8-12
# Return a list of distinct indices.
regex_pattern = r'([0-9]+)([-]([0-9]+))?$'
def expand_index_list(index_string):
  index_list = []
  for index_spec in index_string.split(','):
    mobj = re.match(regex_pattern, index_spec)
    if(mobj == None):
      print('Error: expand_index_list: bad index specification: %s' % (index_spec))
      sys.exit(1)
    index1 = int(mobj.group(1))
    index2 = index1
    if(mobj.group(2) != None):
      index2 = int(mobj.group(3))
    for one_index in range(index1, index2+1):
      index_list.append(one_index)
  return(list(set(index_list)))


#
# Get PCR data from samplesheet JSON file contents.
#
# json_data['sample_index_list']['lanes']
# json_data['sample_index_list']['ranges']
# json_data['sample_index_list']['p7_file']
# json_data['sample_index_list']['p5_file']
#
def get_data_file_dict(json_data):
  data_file_dict = {}
  for sample_index_dict in json_data['sample_index_list']:
    index_ranges = sample_index_dict['ranges'].split(':')
    p7_index_list = expand_index_list(index_ranges[1])
    p5_index_list = expand_index_list(index_ranges[2])
    lane_index_list = expand_index_list(sample_index_dict['lanes'])

    for p7_index in p7_index_list:
      for p5_index in p5_index_list:
        pcr_pair = (int(p7_index), int(p5_index))
        if(not pcr_pair in data_file_dict):
          data_file_dict[pcr_pair] = {}
        for lane_index in lane_index_list:
          data_file_dict[pcr_pair][lane_index] = 1
  return(data_file_dict)


#
# Make a list of dictionaries where each dictionary is
# specifies a cram file for input to cram2bam.
#
def make_data_file_json(data_file_dict, cram_file_dir):
  cram2bam_list = []
  missing_file_list = []
  for pcr_pair in data_file_dict.keys():
    for lane_index in data_file_dict[pcr_pair].keys():
      merge_dict = {}
      (iplate, irow, icol) = index2well_by_col(pcr_pair[1])
      well = '%02d%s' % (icol+1, 'ABCDEFGH'[irow])
      root_file = 'symlink-%03d-Z%04d' % (lane_index, pcr_pair[1])
      in_file = '%s.trim.cram' % (root_file)
      in_path = os.path.join(cram_file_dir, in_file) 
      if(not os.path.exists(in_path)):
        missing_file_list.append(in_path)
      merge_dict['root_file'] = root_file
      merge_dict['in_file'] = in_path
      merge_dict['lane_index'] = lane_index
      merge_dict['pcr7_index'] = pcr_pair[0]
      merge_dict['pcr5_index'] = pcr_pair[1]
      cram2bam_list.append(merge_dict)

  if(len(missing_file_list) > 0):
    print('Error: missing CRAM files in %s:' % (cram_file_dir), file=sys.stderr)
    for missing_file in sorted(missing_file_list):
      print('  %s' % (missing_file), file=sys.stderr)
    sys.exit(1)

  try:
    filename_json = 'cram2bam.json'
    with open(filename_json, 'w') as fh:
      json.dump(cram2bam_list, fh, indent=2)
  except OSError as err:
    print('Error: unable to write output file \"%s\"' % (filename_json), file=sys.stderr)
    sys.exit(1)


if __name__ == '__main__':
  parser = argparse.ArgumentParser(description='A program to make JSON file for cram2bam.')
  parser.add_argument('-i', '--input', required=True, default=None, help='Input JSON samplesheet filename (required string).')
  parser.add_argument('-d', '--cram_dir', required=True, default=None, help='CRAM file directory path.')
  parser.add_argument('-v', '--version', action='version', version=program_version)
  args = parser.parse_args()

  #
  # Read input samplesheet file.
  #
  json_data = read_json(args.input)
  data_file_dict = get_data_file_dict(json_data)

  make_data_file_json(data_file_dict, args.cram_dir)

