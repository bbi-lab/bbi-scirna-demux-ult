#!/usr/bin/env python3

import sys
import json
import argparse
import re
from pathlib import Path


program_version = '0.1.2'

#
# Check JSON samplesheet file.
#   o  check for duplicate combinations of process_group, lanes, rt indices, p7 indices, and p5 indices (done)
#   o  check for a sample name in process groups that share a lane, p7 index, and p5 index
#   o  check for duplicate sample names in each process group (I don't see how to do this.)
#   o  check for different hash files in a process group (too stringent, I think. Different samples in the process group may have different hash files.)
#   o  check for different rt files in a process group
#   o  check for different ligation files in a process group
#   o  check for different p7 files in a process group
#   o  check for different p5 files in a process group
#   o  check for different p7 files in a lane
#   o  check for different p5 files in a lane
#   o  check file existence: rt files
#   o  check file existence: ligation files
#   o  check file existence: p7 files
#   o  check file existence: p5 files
#   o  check file existence: hash files
#


#  sample_index_list.append( { 'sample_id' : row_out['sample_name'],
#                              'ranges' : ':'.join( [ make_index_string( row_out['rt_index_list'] ),
#                                                     make_index_string( row_out['p7_index_list'] ),
#                                                     make_index_string( row_out['p5_index_list'] ) ] ),
#                              'lanes' : lanes,
#                              'tissue' : row_out['tissue'],
#                              'genome' : row_out['genome'],
#                              'hash_file' : row_out['hash_file'],
#                              'sample_flags' : ','.join( row_out['sample_flags'] ),
#                              'external_sample_name' : row_out['external_sample_name'],
#                              'wrap_group' : row_out['wrap_group'],
#                              'rt_file' : row_out['rt_file'],
#                              'ligation_file' : row_out['ligation_file'],
#                              'p7_file' : row_out['p7_file'],
#                              'p5_file' : row_out['p5_file'],
#                              'library' : row_out['library'],
#                              'process_group' : process_group })
#

#
# Read samplesheet json file.
#
def read_json(filename):
  with open(filename, 'r') as fh:
    json_data = json.load(fh)
  return(json_data)


#
# Expand index list.
# Example: 1-4,8-12
# Return a list of distinct indices.
# regex_pattern = r'([0-9]+)([-]([0-9]+))?$'
# def expand_index_list(index_string):
#   index_list = []
#   for index_spec in index_string.split(','):
#     mobj = re.match(regex_pattern, index_spec)
#     if(mobj == None):
#       print('Error: expand_index_list: bad index specification: %s' % (index_spec), file=sys.stderr)
#       sys.exit(1)
#     index1 = int(mobj.group(1))
#     index2 = index1
#     if(mobj.group(2) != None):
#       index2 = int(mobj.group(3))
#     for one_index in range(index1, index2+1):
#       index_list.append(one_index)
#   return(list(set(index_list)))
# 
# 
# 
# def make_distinct_tuples(pcr_data_list):
#   # Make distinct (lane, p7_index, p5_index) tuples.
#   sample_tuples = []
#   for sample_dict in pcr_data_list:
#     lane_index_list = sample_dict['lane_index_list']
#     p7_index_list = sample_dict['p7_index_list']
#     p5_index_list = sample_dict['p5_index_list']
#     for lane in lane_index_list:
#       for p7_index in p7_index_list:
#         for p5_index in p5_index_list:
#           sample_tuples.append((lane, p7_index, p5_index))
#   distinct_tuples = set(sample_tuples)
#   return(distinct_tuples)


#
# Make an index list from a string of index ranges.
#
# index_range_re_pattern = r'([0-9]+)([-]([0-9]+))?$'
# def make_index_list( index_string ):
#   index_list = []
#   for index_range in index_string.split( ',' ):
#     mobj = re.match( index_range_re_pattern, index_range.strip() )
#     index1 = int( mobj.group( 1 ) )
#     index2 = index1
#     if( mobj.group( 2 ) ):
#       index2 = int( mobj.group( 3 ) )
#     for i in range( index1, index2 + 1 ):
#       index_list.append( i )
#   return( index_list )

index_range_re_pattern = r'^([0-9]+)([-]([0-9]+))?$'
def make_index_list( index_string ):
  index_list = []
  for index_range in index_string.split( ',' ):
    mobj = re.match( index_range_re_pattern, index_range.strip() )
    if( mobj == None ):
      print( 'Error: bad index range \'%s\' in \'%s\'' % ( index_range, index_string ), file=sys.stderr )
      sys.exit( 1 )
    index1 = int( mobj.group( 1 ) )
    index2 = index1
    if( mobj.group( 2 ) ):
      index2 = int( mobj.group( 3 ) )
    if( index2 < index1 ):
      print( 'Error: reversed index range \'%s\' in \'%s\'' % ( index_range, index_string ), file=sys.stderr )
      sys.exit( 1 )
    for i in range( index1, index2 + 1 ):
      index_list.append( i )
  return( index_list )


# Note: the first true well_index value is '0'. The
#       well_index value < 0 represents no well.
def index_to_well( well_index, across_row_first ):
  if( well_index < 0 ):
    return( (0, 'none'))
  nrow = 8
  ncol = 12
  ipl = int( well_index / 96 )
  i96 = well_index - ipl * 96
  if across_row_first:
      well_row = chr(65 + int(i96 / ncol))
      well_col = (i96 % ncol) + 1
  else:
      well_row = chr(65 + (i96 % nrow))
      well_col = int(i96 / nrow) + 1

#    well_id = 'P%d-%s%s' % (ipl + 1, well_row, pad_well_col(well_col, zero_pad_col, id_length))
  well_id = '%s%s' % ( well_row, pad_well_col( well_col, True, 2 ) )

  return( (ipl, well_id ) )


def pad_well_col(well_col, zero_pad, id_length):
  if zero_pad:
      template = '%%0%sd' % id_length
  else:
      template = '%s'
  col_id = template % (well_col)
  return col_id


def index_string_to_well_string( index_string, across_row_first, show_plate ):
  well_string = ''
  for item in index_string.split(','):
    mobj = re.match( r'^([0-9]+)([-]([0-9]+))?$', item.strip() )
    if( mobj == None):
      print('Error: index_string_to_well_string: unable to parse index string', file=sys.stderr)
      sys.exit(1)
    ipl, well = index_to_well(int( mobj.group( 1 ) ) - 1, across_row_first)
    # if( ipl == 0 and not show_plate ):
    if( well == 'none' or ( ipl == 0 and not show_plate ) ):
      if( len( well_string ) > 0 ):
        well_string += ','
      well_string += well
    else:
      if( len( well_string ) > 0 ):
        well_string += ','
      well_string += 'P%02d-%s' % ( ipl + 1, well )
    if( mobj.group( 3 ) != None ):
      ipl, well = index_to_well(int( mobj.group( 3 ) ) - 1, across_row_first)
      if( ipl == 0 and not show_plate ):
        well_string += ':%s' % ( well )
      else:
        well_string += ':P%02d-%s' % ( ipl + 1, well )

  return(well_string)


# def make_index_string( index_list ):
#   """
#   Convert a list of (integer) barcode well indices to an index string where
#     o  repeated indices are dropped; that is, keep only distinct indices
#     o  sequences of counting numbers are expressed as ranges, for example, 5 6 7 8 9 => 5-9
#     o  indices and index ranges are separated by commas
#   """
#   index_string = ''
#   if( len( index_list ) == 0 ):
#     return( index_string )
#   index_list.sort()
#   index_prev = None
#   index1 = None
#   for i in index_list:
#     if( index_prev ):
#       if( i == index_prev ):
#         continue
#       elif( i > index_prev + 1 ):
#         if( len( index_string ) > 0 ):
#           index_string += ','
#         if( index_prev > index1 ):
#           index_string += '%d-%d' % ( index1, index_prev )
#         else:
#           index_string += '%d' % ( index_prev )
#         index1 = i
#     else:
#       index1 = i
#     index_prev = i
#   # last index in list
#   if( len( index_string ) > 0 ):
#     index_string += ','
#   if( index_prev > index1 ):
#     index_string += '%d-%d' % ( index1, index_prev )
#   else:
#     index_string += '%d' % ( index_prev )
#   return( index_string )


def write_sample_index_dict(sample_index_dict, prefix):
  print( '%ssample name: %s' % (prefix, sample_index_dict['sample_id']), file=sys.stderr)
  print( '%sgenome: %s' % (prefix, sample_index_dict['genome']), file=sys.stderr)
  print( '%sprocess group: %s' % (prefix, sample_index_dict['process_group']), file=sys.stderr)
  print( '%slanes: %s' % (prefix, sample_index_dict['lanes']), file=sys.stderr)
  (rt_indices, p7_indices, p5_indices) = sample_index_dict['ranges'].split(':')
  print( '%srt wells: %s' % (prefix, index_string_to_well_string(rt_indices, True, True)), file=sys.stderr)
  print( '%sp7 wells: %s' % (prefix, index_string_to_well_string(p7_indices, True, True)), file=sys.stderr)
  print( '%sp5 wells: %s' % (prefix, index_string_to_well_string(p5_indices, False, True)), file=sys.stderr)
  if(len(sample_index_dict['hash_file']) != 0):
    print( '%shash file: %s' % (prefix, sample_index_dict['hash_file']), file=sys.stderr)
  if(len(sample_index_dict['rt_file']) != 0):
    print( '%srt file: %s' % (prefix, sample_index_dict['rt_file']), file=sys.stderr)
  if(len(sample_index_dict['p7_file']) != 0):
    print( '%sp7 file: %s' % (prefix, sample_index_dict['p7_file']), file=sys.stderr)
  if(len(sample_index_dict['p5_file']) != 0):
    print( '%sp5 file: %s' % (prefix, sample_index_dict['p5_file']), file=sys.stderr)
  if(len(sample_index_dict['ligation_file']) != 0):
    print( '%sligation file: %s' % (prefix, sample_index_dict['ligation_file']), file=sys.stderr)

  return( 0 )


#
# Check that each (lane, p5) pair uses at most one p7 index.
# CRAM files are identified by lane and p5 index only, so reads
# from different p7 primers in the same lane and p5 cannot be
# separated; make_cram2bam_json would launch one cram2bam job per
# p7 index on the same CRAM file, duplicating and mislabelling reads.
#
def check_one_p7_per_lane_p5(sample_index_list):
  # (lane, p5) -> {p7: set of sample_ids}
  p7_map = dict()
  for sample_index_dict in sample_index_list:
    (rt_indices, p7_indices, p5_indices) = sample_index_dict['ranges'].split(':')
    for lane in make_index_list(sample_index_dict['lanes']):
      for p5_index in make_index_list(p5_indices):
        for p7_index in make_index_list(p7_indices):
          p7_map.setdefault((lane, p5_index), dict()).setdefault(p7_index, set()).add(sample_index_dict['sample_id'])
        
  conflicts = [(key, p7_dict) for key, p7_dict in sorted(p7_map.items()) if len(p7_dict) > 1]
  if(len(conflicts) == 0):
    return(False)
 
  print('Error: more than one p7 index in a lane and p5 index; the CRAM files', file=sys.stderr)
  print('       are not split by p7, so these reads cannot be separated', file=sys.stderr)
  for (lane, p5_index), p7_dict in conflicts:
    print('  lane %d p5 %d:' % (lane, p5_index), file=sys.stderr)
    for p7_index in sorted(p7_dict):
      print('    p7 %d: samples %s' % (p7_index, ', '.join(sorted(p7_dict[p7_index]))), file=sys.stderr)
  return(True)


#
# Check that no rows have the same set of
#   o  process group
#   o  lanes
#   o  rt indices
#   o  p7 indices
#   o  p5 indices
#
# Strategy
#   o  form strings that store the information
#   o  expand the lanes, rt, ligation, p7, and p5 indices to check for intersections
#   o  sort the strings
#   o  check for duplicate strings
#
def check_for_duplicate_combinations(sample_index_list):
  error_flag = False
  # Use sample_index_subdict_lookup for reporting duplicates.
  sample_index_subdict_lookup = dict()
  entry_list = list()
  for sample_index_dict in sample_index_list:
    process_group = sample_index_dict['process_group']
    (rt_indices, p7_indices, p5_indices) = sample_index_dict['ranges'].split(':')
    sample_index_subdict = {'sample_id' : sample_index_dict['sample_id'],
                            'genome' : sample_index_dict['genome'],
                            'process_group' : process_group,
                            'lanes' : sample_index_dict['lanes'],
                            'ranges' : sample_index_dict['ranges'],
                            'hash_file' : sample_index_dict['hash_file'],
                            'rt_file' : sample_index_dict['rt_file'],
                            'ligation_file' : sample_index_dict['ligation_file'],
                            'p7_file' : sample_index_dict['p7_file'],
                            'p5_file' : sample_index_dict['p5_file']}
    lanes_list = make_index_list(sample_index_dict['lanes'])
    rt_index_list = make_index_list(rt_indices)
    p7_index_list = make_index_list(p7_indices)
    p5_index_list = make_index_list(p5_indices)
    for lane in lanes_list:
      for rt_index in rt_index_list:
        for p7_index in p7_index_list:
          for p5_index in p5_index_list:
            entry_string = '%s|%s|%s|%s|%s' % (process_group, 
                                               lane,
                                               rt_index,
                                               p7_index,
                                               p5_index)
            entry_list.append(entry_string)
            if(not entry_string in sample_index_subdict_lookup):
              sample_index_subdict_lookup[entry_string] = list()
            sample_index_subdict_lookup[entry_string].append(sample_index_subdict)
  entry_list.sort()
  dup_entry_list = list()
  for i in range(1,len(entry_list)):
    if(entry_list[i] == entry_list[i-1]):
      if(not entry_list[i] in dup_entry_list):
        dup_entry_list.append(entry_list[i])
  if(len(dup_entry_list) != 0):
    error_flag = True
    dup_subdict_list = []
    for dup_entry in dup_entry_list:
      for subdict in sample_index_subdict_lookup[dup_entry]:
        if(not subdict in dup_subdict_list):
          dup_subdict_list.append(subdict)
    print('Error: duplicate combination of process_group, lanes, rt_indices, p7_indices, and p5_indices', file=sys.stderr)
    for subdict in dup_subdict_list:
      write_sample_index_dict(subdict, '  ')
      print('  --', file=sys.stderr)
  return(error_flag)


def check_for_rt_conflicts(sample_index_list):
  # (lane, rt, p7, p5) -> {sample_id: sample_index_dict}
  claims = dict()
  for sample_index_dict in sample_index_list:
    sample_id = sample_index_dict['sample_id']
    (rt_indices, p7_indices, p5_indices) = sample_index_dict['ranges'].split(':')
    for lane in make_index_list(sample_index_dict['lanes']):
      for rt_index in make_index_list(rt_indices):
        for p7_index in make_index_list(p7_indices):
          for p5_index in make_index_list(p5_indices):
            key = (lane, rt_index, p7_index, p5_index)
            claims.setdefault(key, dict())[sample_id] = sample_index_dict

  # Group conflicting combinations by the set of samples involved
  # so that each conflict is reported once.
  conflict_groups = dict()
  for key, sample_dicts in claims.items():
    if(len(sample_dicts) > 1):
      conflict_groups.setdefault(tuple(sorted(sample_dicts)), list()).append(key)

  if(len(conflict_groups) == 0):
    return(False)

  print('Error: RT wells assigned to more than one sample in the same lane, p7 index, and p5 index', file=sys.stderr)
  print('       (cram2bam requires that each RT well map to one sample; process_group is ignored)', file=sys.stderr)
  for sample_ids, keys in sorted(conflict_groups.items()):
    keys.sort()
    (lane, rt_index, p7_index, p5_index) = keys[0]
    print('  samples %s share %d lane/rt/p7/p5 combination(s), first: lane %d rt %d p7 %d p5 %d' %
          (', '.join(sample_ids), len(keys), lane, rt_index, p7_index, p5_index), file=sys.stderr)
    for sample_id in sample_ids:
      write_sample_index_dict(claims[keys[0]][sample_id], '    ')
      print('    --', file=sys.stderr)
  return(True)


#
# Check that a sample name that is in more than one process group
# does not share a (lane, p7, p5) combination between the groups.
# The demultiplexed BAM files are named by sample name, lane, p7 index,
# and p5 index only, so the reads of such groups are written to the same
# file, and each process group would be given the reads of both.
#
def check_process_group_collisions(sample_index_list):
  # (sample_id, lane, p7, p5) -> set of process_groups
  group_map = dict()
  for sample_index_dict in sample_index_list:
    sample_id = sample_index_dict['sample_id']
    process_group = int(sample_index_dict['process_group'])
    (rt_indices, p7_indices, p5_indices) = sample_index_dict['ranges'].split(':')
    for lane in make_index_list(sample_index_dict['lanes']):
      for p7_index in make_index_list(p7_indices):
        for p5_index in make_index_list(p5_indices):
          group_map.setdefault((sample_id, lane, p7_index, p5_index), set()).add(process_group)

  # Report each sample and set of process groups once.
  conflicts = dict()
  for (sample_id, lane, p7_index, p5_index), process_groups in group_map.items():
    if(len(process_groups) > 1):
      conflicts.setdefault((sample_id, tuple(sorted(process_groups))), list()).append((lane, p7_index, p5_index))

  if(len(conflicts) == 0):
    return(False)

  print('Error: sample name in more than one process_group with the same lane, p7 index, and p5 index', file=sys.stderr)
  print('       (the demultiplexer cannot separate these process groups; rename the samples or use', file=sys.stderr)
  print('       distinct lanes or PCR wells)', file=sys.stderr)
  for (sample_id, process_groups), keys in sorted(conflicts.items()):
    (lane, p7_index, p5_index) = min(keys)
    print('  sample %s process_groups %s share %d lane/p7/p5 combination(s), first: lane %d p7 %s p5 %s' %
          (sample_id, ', '.join(str(i) for i in process_groups), len(keys), lane,
           index_string_to_well_string(str(p7_index), True, True) if p7_index > 0 else 'none',
           index_string_to_well_string(str(p5_index), False, True) if p5_index > 0 else 'none'), file=sys.stderr)
  return(True)


def check_file_process_group(sample_index_list, file_type):
  error_flag = False
  file_dict = dict()
  for sample_index_dict in sample_index_list:
    process_group = sample_index_dict['process_group']
    file_name = sample_index_dict[file_type]  
    if(not process_group in file_dict):
      file_dict[process_group] = list()
    if(not file_name in file_dict[process_group]):
      file_dict[process_group].append(file_name)

  for process_group in file_dict:
    if(len(file_dict[process_group]) > 1):
      error_flag = True
      print('Error: more than one %s in process group \'%s\'' % (file_type, process_group), file=sys.stderr)
      for file_name in file_dict[process_group]:
        if(len(file_name) > 0):
          print('  %s' % (file_name), file=sys.stderr)
        else:
          print('  <empty string>', file=sys.stderr)
  return(error_flag)


def check_file_lanes(sample_index_list, file_type):
  error_flag = False
  file_dict = dict()
  for sample_index_dict in sample_index_list:
    lanes = sample_index_dict['lanes']
    lanes_list = make_index_list(lanes)
    file_name = sample_index_dict[file_type]
    for lane in lanes_list:
      if(not lane in file_dict):
        file_dict[lane] = list()
      if(not file_name in file_dict[lane]):
        file_dict[lane].append(file_name)

  for lane in file_dict:
    if(len(file_dict[lane]) > 1):
      error_flag = True
      print('Error: more than one %s in lane \'%s\'' % (file_type, lane), file=sys.stderr)
      for file_name in file_dict[lane]:
        if(len(file_name) > 0):
          print('  %s' % (file_name), file=sys.stderr)
        else:
          print('  <empty string>', file=sys.stderr)
  return(error_flag)


def check_for_file(file_path_str):
  file_path = Path(file_path_str)
  if(len(file_path_str) > 0 and file_path.is_file() == False):
    return(1)
  return(0)


def check_files_exist(sample_index_list):
  file_type_list = ['rt_file', 'ligation_file', 'p7_file', 'p5_file', 'hash_file']
  missing_file_list = list()
  for sample_index_dict in sample_index_list:
    for file_type in file_type_list:
      file_path = sample_index_dict[file_type]
      if(check_for_file(file_path) == 0):
        continue
      missing_file_list.append((sample_index_dict['sample_id'],file_path))
  error_flag = False
  if(len(missing_file_list) > 0 ):
    error_flag = True
    missing_file_set = set(missing_file_list)
    print('Error: unable to read files:', file=sys.stderr)
    for missing_file in missing_file_set:
      print('  %s for sample %s' % (missing_file[1], missing_file[0]), file=sys.stderr)
  return(error_flag)


if __name__ == '__main__':
  parser = argparse.ArgumentParser(description='A program to check JSON samplesheet file.')
  parser.add_argument('-i', '--input', required=True, default=None, help='Input JSON samplesheet filename (required string).')
  parser.add_argument('-v', '--version', action='version', version=program_version)
  args = parser.parse_args()

  
  json_data = read_json(args.input)
  sample_index_list = json_data['sample_index_list']

  exit_flag = 0
  error_flag = check_for_duplicate_combinations(sample_index_list)
  if(error_flag):
    exit_flag = 1

  error_flag = check_one_p7_per_lane_p5(sample_index_list)
  if(error_flag):
    exit_flag = 1

  error_flag = check_for_rt_conflicts(sample_index_list)
  if(error_flag):
    exit_flag = 1

  error_flag = check_process_group_collisions(sample_index_list)
  if(error_flag):
    exit_flag = 1

#  error_flag = check_file_process_group(sample_index_list, 'hash_file')
#  if(error_flag):
#    exit_flag = 1

  error_flag = check_file_process_group(sample_index_list, 'rt_file')
  if(error_flag):
    exit_flag = 1

  error_flag = check_file_lanes(sample_index_list, 'rt_file')
  if(error_flag):
    exit_flag = 1

  error_flag = check_file_process_group(sample_index_list, 'ligation_file')
  if(error_flag):
    exit_flag = 1

  error_flag = check_file_lanes(sample_index_list, 'ligation_file')
  if(error_flag):
    exit_flag = 1

  error_flag = check_file_process_group(sample_index_list, 'p7_file')
  if(error_flag):
    exit_flag = 1

  error_flag = check_file_lanes(sample_index_list, 'p7_file')
  if(error_flag):
    exit_flag = 1

  error_flag = check_file_process_group(sample_index_list, 'p5_file')
  if(error_flag):
    exit_flag = 1

  error_flag = check_file_lanes(sample_index_list, 'p5_file')
  if(error_flag):
    exit_flag = 1

  error_flag = check_files_exist(sample_index_list)
  if(error_flag):
    exit_flag = 1

  sys.exit(exit_flag)

