import os
import pandas as pd
from Bio import motifs

def sanity_checks_internal(mapping_table: str, base_folder: str = None):

    correct_int_lines = []
    wrong_int_lines = []

    isheader = True
    with open(mapping_table, "r", encoding="utf-8") as infile:
        for line in infile:
            if isheader:
                correct_int_lines.append(line.strip())
                wrong_int_lines.append(line.strip())
                isheader = False
            else:
                line_to_write = line.strip()
                line_list = line.split('\t')
                file_here = os.path.basename(line_list[1])
                if base_folder is not None:
                    file_here = os.path.join(
                        base_folder,
                        file_here)
                if file_here.endswith("jaspar"):
                    continue
                if not os.path.exists(file_here):
                    # check if file exists
                    wrong_int_lines.append(line_to_write)
                else:
                    # check if narrowpeaks file is not empty
                    with open(file_here, 'r', encoding="utf-8") as npfile:
                        lines = len(npfile.readlines())
                        if lines == 0:
                            wrong_int_lines.append(line_to_write)
                        else:
                            correct_int_lines.append(line_to_write)

    return wrong_int_lines, correct_int_lines

def sanity_checks_external(mapping_table: str, base_folder: str = None):

    warning_lines = []
    correct_ext_lines = []
    wrong_ext_lines = []

    isheader = True
    with open(mapping_table, "r", encoding="utf-8") as infile:
        for line in infile:
            if isheader:
                correct_ext_lines.append(line.strip())
                wrong_ext_lines.append(line.strip())
                isheader = False
            else:
                line_to_write = line.strip()
                line_list = line.split('\t')
                file_here = os.path.basename(line_list[1])
                if base_folder is not None:
                    file_here = os.path.join(
                        base_folder,
                        file_here)
                if file_here.endswith("narrowPeak"):
                    continue
                if not os.path.exists(file_here):
                    # check if file exists
                    wrong_ext_lines.append(line_to_write)
                else:
                    with open(file_here, 'r', encoding="utf-8") as jaspar_file:
                        try:
                            jaspar_in = motifs.read(jaspar_file, "jaspar")
                            jaspar_df = pd.DataFrame(jaspar_in.counts)
                            not_int = False
                            for col in jaspar_df:
                                # check if all values are integer
                                if not jaspar_df[col].apply(float.is_integer).all():
                                    not_int = True
                            if not_int:
                                wrong_ext_lines.append(line_to_write)
                            else:
                                correct_ext_lines.append(line_to_write)
                            if len(set(jaspar_df.sum(axis=1))) != 1:
                                # check if not all position has the same number of bases
                                warning_lines.append(
                                    f"{file_here} positions are unequal: {jaspar_df.sum(axis=1)}")
                        except ValueError:
                            wrong_ext_lines.append(line_to_write)

    return warning_lines, correct_ext_lines, wrong_ext_lines
