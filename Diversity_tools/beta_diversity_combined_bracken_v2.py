#!/usr/bin/env python
import os
import sys
import argparse
import numpy as np
import pandas as pd
from scipy.spatial.distance import braycurtis


def parse_arguments():
    parser = argparse.ArgumentParser(description='Calculate Bray-Curtis dissimilarity metrics.')
    parser.add_argument('-i', '--input', '--input-files', '--inputs', required=True, dest='in_files', nargs='+',
                        help='Input files (one per community) for which to compare for Bray-Curtis dissimilarity metrics')
    parser.add_argument('--type', required=False, default='single', dest='filetype',
                        choices=['single', 'simple', 'bracken', 'kreport', 'kreport2', 'krona'],
                        help='Type of input file[s]: single, simple [tab-delimited, specify --cols], bracken, kreport, kreport2, krona.')
    parser.add_argument('--cols', '--columns', dest='cols', required=False, default='1,2',
                        help='Specify category/counts separated by single comma: cat,counts (1 = first col)')
    parser.add_argument('--level', '-l', dest='lvl', required=False, default='all', choices=['all', 'S', 'G', 'F', 'O'],
                        help='For Kraken or Krona files, taxonomy level for which to compare samples. Default: all')
    return parser.parse_args()

def read_single_file(file, count_col, categ_col):
    i2totals = {}
    i2counts = {}
    i2names = {}
    num_samples = 0
    num_categories = 0

    header = True
    with open(file, 'r') as f:
        for line in f:
            l_vals = line.strip().split("\t")
            if header:
                s_count = 0
                for i in range(count_col, len(l_vals)):
                    sample_name = l_vals[i].split('_bracken_report')[0]
                    i2names[s_count] = sample_name
                    i2counts[s_count] = {}
                    i2totals[s_count] = 0
                    s_count += 1
                num_samples = s_count
                header = False
            else:
                s_count = 0
                curr_categ = l_vals[categ_col]
                for i in range(count_col, len(l_vals)):
                    if int(l_vals[i]) > 0:
                        i2totals[s_count] += int(l_vals[i])
                        i2counts[s_count][curr_categ] = int(l_vals[i])
                    s_count += 1
                num_categories += 1
    return i2totals, i2counts, i2names, num_samples, num_categories

def read_multiple_files(files, count_col, categ_col, taxlvl_col, filetype, level):
    i2totals = {}
    i2counts = {}
    i2names = {}
    genus = {}
    num_samples = 0

    for f in files:
        with open(f, 'r') as i_file:
            sample_name = f.split('_bracken_report')[0]
            i2names[num_samples] = sample_name
            i2totals[num_samples] = 0
            i2counts[num_samples] = {}
            genus[num_samples] = {}

            for line in i_file:
                l_vals = line.strip().split("\t")
                if len(l_vals) == 0 or (not l_vals[count_col].isdigit()) or l_vals[0] == '#':
                    continue
                if int(l_vals[count_col]) > 0:
                    if filetype == "krona":
                        for i in range(count_col, len(l_vals)):
                            if l_vals[i].startswith(level.lower() + "__") or level == "all":
                                categ_col = i
                                tax_name = l_vals[categ_col]
                                i2totals[num_samples] += int(l_vals[count_col])
                                if not tax_name in i2counts[num_samples]:
                                    i2counts[num_samples][tax_name] = 0
                                i2counts[num_samples][tax_name] += int(l_vals[count_col])
                    else:
                        if l_vals[taxlvl_col][0] == level or level == "all":
                            tax_id = l_vals[categ_col]
                            genus[num_samples][tax_id] = l_vals[0]
                            i2totals[num_samples] += int(l_vals[count_col])
                            if tax_id not in i2counts[num_samples]:
                                i2counts[num_samples][tax_id] = 0
                            i2counts[num_samples][tax_id] += int(l_vals[count_col])
            num_samples += 1
    return i2totals, i2counts, i2names, num_samples

def calculate_bray_curtis(i2totals, i2counts, num_samples):
    bc = np.zeros((num_samples, num_samples))
    for i in range(num_samples):
        i_tot = i2totals[i]
        for j in range(i + 1, num_samples):
            j_tot = i2totals[j]
            C_ij = sum(min(i2counts[i].get(cat, 0), i2counts[j].get(cat, 0)) for cat in i2counts[i])
            bc_ij = 1.0 - ((2.0 * C_ij) / float(i_tot + j_tot))
            bc[i][j] = bc_ij
            bc[j][i] = bc_ij
    return bc

def print_matrix(i2names, i2totals, bc, num_samples):
    for i in i2names:
        print(f"#{i}\t{i2names[i]} ({i2totals[i]} reads)")
    print("x", end="")
    for i in range(num_samples):
        print(f"\t{i}", end="")
    print()
    for i in range(num_samples):
        print(f"{i}", end="")
        for j in range(num_samples):
            if i <= j:
                print(f"\t{bc[i][j]:0.3f}", end="")
            else:
                print("\tx.xxx", end="")
        print()



import pandas as pd
import numpy as np
from scipy.spatial.distance import braycurtis
import argparse

def main(input_file, file_type, taxonomy_level):
    # Load the combined Bracken file
    df = pd.read_csv(input_file, sep='\t')
    
    # Filter data by the specified taxonomy level
    df_filtered = df[df['taxonomy_lvl'] == taxonomy_level]

    # Extract the columns ending with '_frac'
    frac_columns = [col for col in df_filtered.columns if col.endswith('_frac')]
    
    # Extract the abundance data with only '_frac' columns
    abundance_data = df_filtered[frac_columns]
    
    # Shorten the sample names
    samples = [col.replace('_bracken_report.txt_frac', '') for col in abundance_data.columns]
    abundance_data.columns = samples

    # Compute Bray-Curtis distance matrix
    distance_matrix = pd.DataFrame(index=samples, columns=samples)

    for i in range(len(samples)):
        for j in range(i, len(samples)):
            dist = braycurtis(abundance_data.iloc[:, i], abundance_data.iloc[:, j])
            distance_matrix.iloc[i, j] = dist
            distance_matrix.iloc[j, i] = dist
    
    # Save the distance matrix to a file
    output_file = f'beta_diversity_{file_type}_{taxonomy_level}_output.txt'
    distance_matrix.to_csv(output_file, sep='\t', index=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Compute Bray-Curtis distance matrix.')
    parser.add_argument('-i', '--input_file', required=True, help='Input file (combined Bracken file)')
    parser.add_argument('--type', required=True, help='File type (e.g., bracken)')
    parser.add_argument('--level', required=True, help='Taxonomy level (e.g., S for species)')
    args = parser.parse_args()

    main(args.input_file, args.type, args.level)

