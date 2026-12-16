#!/usr/bin/env python3

#
# Check a cram2bam hash read TSV file (*.hash_reads.tsv) for
# internal consistency. cram2bam builds the read name and the
# cell barcode column from the same well names, so for each row
#   o  the cell barcode (column 2) must equal
#      <p5 well>_<p7 well>_<rt well>_<lig name> taken from the read name
#   o  the read name prefix must be <sample>-P5<p5 well>-P7<p7 well>_<n>
#   o  the UMI (column 5) must equal the UMI at the end of the read name
#   o  optionally, the RT and ligation barcode sequences (columns 3 and 4)
#      must map to the RT well and ligation name in the read name, using
#      the barcode files given with -r and -l
#
# Read name format (src/cram2bam/src/main.rs):
#   <sample>-P5<p5>-P7<p7>_<n>|<sample>|<p5>|<p7>|<rt>_<lig>|<umi>
#   e.g. 25.0340-P5P01-E01-P7none_1732|25.0340|P01-E01|none|P08-H12_LIG53|CGGGGTAC
#

import sys
import csv
import argparse


HEADER_TAIL = ['rt_barcode', 'lig_barcode', 'umi_sequence', 'hash_sequence']
BARCODE_COLUMN_NAMES = ['encoded_read_barcode', 'cell_barcode']


#
# Read a barcode file with lines '<name>\t<sequence>' and return
# a dict that maps sequence to name.
#
def read_barcode_file(filename):
  seq_to_name = dict()
  with open(filename) as fh:
    for line in fh:
      line = line.strip()
      if(len(line) == 0 or line.startswith('#')):
        continue
      fields = line.split()
      seq_to_name[fields[1]] = fields[0]
  return(seq_to_name)


def check_row(row, rt_map, lig_map):
  problems = list()
  if(len(row) != 6):
    return(['expected 6 columns, found %d' % (len(row))])
  (read_name, cell_barcode, rt_seq, lig_seq, umi, hash_seq) = row

  parts = read_name.split('|')
  if(len(parts) != 6):
    return(['read name has %d \'|\'-separated fields, expected 6' % (len(parts))])
  (prefix, sample, p5_well, p7_well, rt_lig, umi_in_name) = parts
  (rt_well, sep, lig_name) = rt_lig.partition('_')
  if(sep == ''):
    return(['read name RT/ligation field \'%s\' has no \'_\'' % (rt_lig)])

  expected_prefix = '%s-P5%s-P7%s_' % (sample, p5_well, p7_well)
  if(not prefix.startswith(expected_prefix)):
    problems.append('read name prefix \'%s\' does not start with \'%s\'' % (prefix, expected_prefix))

  expected_barcode = '_'.join([p5_well, p7_well, rt_well, lig_name])
  if(cell_barcode != expected_barcode):
    problems.append('cell barcode \'%s\' != \'%s\' from read name' % (cell_barcode, expected_barcode))

  if(umi != umi_in_name):
    problems.append('UMI \'%s\' != \'%s\' from read name' % (umi, umi_in_name))

  if(rt_map is not None and rt_map.get(rt_seq) != rt_well):
    problems.append('RT sequence %s maps to %s, read name has %s' % (rt_seq, rt_map.get(rt_seq, 'unknown'), rt_well))

  if(lig_map is not None and lig_map.get(lig_seq) != lig_name):
    problems.append('ligation sequence %s maps to %s, read name has %s' % (lig_seq, lig_map.get(lig_seq, 'unknown'), lig_name))

  if(len(hash_seq) == 0):
    problems.append('empty hash sequence')

  return(problems)


if __name__ == '__main__':
  parser = argparse.ArgumentParser(description='A program to check a cram2bam hash read TSV file for internal consistency.')
  parser.add_argument('-i', '--input', required=True, help='Input hash read TSV filename.')
  parser.add_argument('-r', '--rt_barcodes', default=None, help='Optional RT barcode file used for the run.')
  parser.add_argument('-l', '--ligation_barcodes', default=None, help='Optional ligation barcode file used for the run.')
  parser.add_argument('-n', '--max_report', type=int, default=10, help='Maximum number of bad rows to report (default 10).')
  args = parser.parse_args()

  rt_map = read_barcode_file(args.rt_barcodes) if args.rt_barcodes else None
  lig_map = read_barcode_file(args.ligation_barcodes) if args.ligation_barcodes else None

  num_rows = 0
  num_bad = 0
  with open(args.input, newline='') as fh:
    reader = csv.reader(fh, delimiter='\t')
    header = next(reader, None)
    if(header is None or len(header) != 6 or header[0] != 'read_name' or
       header[1] not in BARCODE_COLUMN_NAMES or header[2:] != HEADER_TAIL):
      print('Error: unexpected header in %s: %s' % (args.input, header), file=sys.stderr)
      sys.exit(1)

    for line_number, row in enumerate(reader, start=2):
      num_rows += 1
      problems = check_row(row, rt_map, lig_map)
      if(len(problems) > 0):
        num_bad += 1
        if(num_bad <= args.max_report):
          print('line %d: %s' % (line_number, '; '.join(problems)), file=sys.stderr)

  print('%d rows checked, %d rows with problems' % (num_rows, num_bad))
  sys.exit(1 if num_bad > 0 else 0)
