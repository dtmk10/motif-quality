#!/usr/bin/python

# select top k motifs from CentriMo based on p values

import re
import os
import argparse
import pandas as pd


parser = argparse.ArgumentParser(description='Select top k motifs from CentriMo based on E values')
parser.add_argument(
    '--centrimo_tsv', dest='centrimo_tsv',
    type=str,
    help='Path to centrimo.tsv')
parser.add_argument(
    '--dataset_id', dest='dataset_id',
    type=str,
    help='Name of the dataset')
parser.add_argument(
    '--genome', dest='genome',
    type=str,
    help='ID of the reference genome')
parser.add_argument(
    '--tf', dest='tf',
    type=str,
    help='Name of the TF')
parser.add_argument(
    '--number_motifs', dest='number_motifs',
    type=int,
    help='Number of motifs to be selected')
parser.add_argument(
    '--trimmed_motif', dest='trimmed_motif',
    type=str,
    help='Path to the trimmed motif file')
parser.add_argument(
    '--sites_files', dest='sites_files',
    type=str, nargs='+',
    help='Path to ft files from RSAT')
parser.add_argument(
    '--trimmed_values', dest='trimmed_values',
    type=str,
    help='Path to trim_values.txt file')

args = parser.parse_args()

centrimo_values = []
with open(args.centrimo_tsv, encoding="utf-8") as file:
    for line in file:
        if line.startswith('#') or line == "\n":
            continue
        centrimo_values.append(line.rstrip().split("\t"))

header = centrimo_values[0]
centrimo_df = pd.DataFrame(centrimo_values[1:], columns=header)
centrimo_df.sort_values(by=["E-value"], ascending=False, inplace=True)

motif_ids = centrimo_df.loc[centrimo_df.index[:args.number_motifs], "motif_id"].tolist()
cent_eval = centrimo_df.loc[centrimo_df.index[:args.number_motifs], "E-value"].tolist()

for current_id, current_eval in zip(motif_ids, cent_eval):
    os.makedirs(f"{args.dataset_id}-{args.genome}-{args.tf}", exist_ok=True)
    # save ids into filename
    motif_id_filename = f"{args.dataset_id}-{args.genome}-{args.tf}/{current_id}.id"
    with open(motif_id_filename, 'w+', encoding='utf-8') as idout:
        idout.write(current_id)
    # save pvalues into filename
    pval_filename = f"{args.dataset_id}-{args.genome}-{args.tf}/{current_eval}_val.eval"
    with open(pval_filename, 'w+', encoding='utf-8') as pvalout:
        pvalout.write(current_eval)
    # select from sites
    siteout_filename = f"{args.dataset_id}-{args.genome}-{args.tf}/{current_id}.ft"
    with open(siteout_filename, 'w+', encoding='utf-8') as siteout:
        site_header = "site\tft_type\tmotif_name\tstrand\tstart\tend\tsequence\tweight\n"
        siteout.write(site_header)
        for site_file in args.sites_files:
            with open(site_file, encoding='utf-8') as sitefile:
                for siteline in sitefile:
                    if re.search(current_id, siteline):
                        if not siteline.startswith(";"):
                            siteout.write(siteline)
    # select from trim values
    timvalue_filename = f"{args.dataset_id}-{args.genome}-{args.tf}/{current_id}_trim_values.txt"
    with open(timvalue_filename, 'w+', encoding='utf-8') as trimvalout:
        with open(args.trimmed_values, encoding='utf-8') as trimvalfile:
            trim_header = [next(trimvalfile) for _ in range(1)]
            trimvalout.writelines(trim_header)
            for trimvalline in trimvalfile:
                if re.search(current_id, trimvalline):
                    trimvalout.write(trimvalline)
    # select from trimmed motifs
    motifout_filename = f"{args.dataset_id}-{args.genome}-{args.tf}/{current_id}_trimmed.meme"
    with open(motifout_filename, 'w+', encoding='utf-8') as motifout:
        with open(args.trimmed_motif, encoding='utf-8') as trimmedfile:
            meme_header = [next(trimmedfile) for _ in range(9)]
            motifout.writelines(meme_header)
            found_line = False
            for memeline in trimmedfile:
                if found_line:
                    info_line = memeline
                    motifout.write(info_line)
                    motif_width = info_line.split("w=")[1].split(" ")[1]
                    motif_lines = [next(trimmedfile) for _ in range(int(motif_width))]
                    motifout.writelines(motif_lines)
                    found_line = False
                if re.search(current_id, memeline):
                    motifout.write(memeline)
                    found_line = True
    