#!/usr/bin/python

# check motif file content:
# if not integers: format issue → subset mapping file and output the wrong ones separately
# if not the same number → warning and flag which ones in a log
import argparse
import os
from sanity_check_functions import sanity_checks_external, sanity_checks_internal


parser = argparse.ArgumentParser(description='External motif content checking')
parser.add_argument(
    '-m', '--mapping_table', dest='mapping_table',
    type=str,
    help='Path to the mapping table')

args = parser.parse_args()

warning_file = "format_warnings.log"
correct_ext_file = "correct_external.tsv"
wrong_ext_file = "wrong_external.tsv"

warning_lines, correct_ext_lines, wrong_ext_lines = sanity_checks_external(args.mapping_table)

with open(warning_file, "w+", encoding="utf-8") as warningout:
    warningout.write('\n'.join(warning_lines) + '\n')

with open(wrong_ext_file, "w+", encoding="utf-8") as exterrorout:
    exterrorout.write('\n'.join(wrong_ext_lines) + '\n')

with open(correct_ext_file, "w+", encoding="utf-8") as extcorrectout:
    extcorrectout.write('\n'.join(correct_ext_lines) + '\n')

correct_int_file = "correct_internal.tsv"
wrong_int_file = "wrong_internal.tsv"

wrong_int_lines, correct_int_lines = sanity_checks_internal(args.mapping_table)

with open(wrong_int_file, "w+", encoding="utf-8") as interrorout:
    interrorout.write('\n'.join(wrong_int_lines) + '\n')

with open(correct_int_file, "w+", encoding="utf-8") as intcorrectout:
    intcorrectout.write('\n'.join(correct_int_lines) + '\n')
