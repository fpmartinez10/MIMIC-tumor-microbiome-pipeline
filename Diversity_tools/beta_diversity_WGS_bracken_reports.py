#!/usr/bin/env python
################################################################
# bray_curtis.py takes multiple reports of classifications or
# abundances and calculates a matrix of Bray-Curtis dissimilarity
# metrics
# Copyright (C) 2019 Jennifer Lu, jlu26@jhmi.edu
#
# This file is part of KrakenTools
# KrakenTools is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 3 of the license, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program; if not, see <http://www.gnu.org/licenses/>.
################################################################
import os
import sys
import argparse
import numpy as np

####################################################################
# Main method
def main():
    # Parse arguments
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', '--input-files',
                        '--inputs', required=True, dest='in_files', nargs='+',
                        help='Input files (one per community) for which to compare for '
                             'Bray-Curtis dissimilarity metrics')
    parser.add_argument('--type', required=False, default='single', dest='filetype',
                        choices=['single', 'simple', 'bracken', 'kreport', 'kreport2', 'krona'],
                        help='Type of input file[s]: single, simple [tab-delimited, specify --cols], '
                             'bracken, kreport, kreport2, krona. See docs for details')
    parser.add_argument('--cols', '--columns', dest='cols', required=False, default='1,2',
                        help='Specify category/counts separated by a single comma: cat,counts (1 = first col)')
    parser.add_argument('--level', '-l', dest='lvl', required=False, default='all',
                        choices=['all', 'S', 'G', 'F', 'O'],
                        help='For Kraken or Krona files, taxonomy level for which to compare samples. Default: all')
    args = parser.parse_args()

    #################################################
    # Determine sample names from file paths
    sample_names = [os.path.basename(f).split("__")[0] for f in args.in_files]

    #################################################
    # Test input files
    in2counts = {}
    for f in args.in_files:
        if not os.path.isfile(f):
            sys.stderr.write(f"File {f} not found\n")
            exit(1)

    #################################################
    # Determine columns for extracting
    categ_col = -1
    count_col = -1
    if args.filetype in ['single', 'simple']:
        if ',' not in args.cols:
            sys.stderr.write("Please specify columns as 'a,b' where a = column of category, b = column of counts\n")
            exit(1)
        else:
            [categ_col, count_col] = args.cols.split(',')
            if not categ_col.isdigit() or not count_col.isdigit():
                sys.stderr.write(f"Invalid column values: {args.cols}\n")
                exit(1)
            categ_col = int(categ_col) - 1
            count_col = int(count_col) - 1
    elif args.filetype == "bracken":
        categ_col = 0
        count_col = 5
        taxlvl_col = 2
    elif args.filetype in ["kreport", "kreport2"]:
        categ_col = 4
        count_col = 2
        taxlvl_col = 3
    elif args.filetype == "krona":
        categ_col = 1
        count_col = 0

    #################################################
    # Step 1: Read in samples
    i2totals = {}
    i2counts = {}
    num_samples = 0

    for f in args.in_files:
        i2totals[num_samples] = 0
        i2counts[num_samples] = {}

        with open(f, 'r') as infile:
            for line in infile:
                l_vals = line.strip().split("\t")

                # Skip empty lines, headers, or comments
                if len(l_vals) == 0 or (not l_vals[count_col].isdigit()) or l_vals[0] == '#':
                    continue

                if int(l_vals[count_col]) > 0:
                    tax_id = l_vals[categ_col]
                    i2totals[num_samples] += int(l_vals[count_col])
                    if tax_id not in i2counts[num_samples]:
                        i2counts[num_samples][tax_id] = 0
                    i2counts[num_samples][tax_id] += int(l_vals[count_col])
        num_samples += 1

    #################################################
    # Step 2: Calculate Bray-Curtis dissimilarities
    bc = np.zeros((num_samples, num_samples))
    for i in range(num_samples):
        for j in range(i + 1, num_samples):
            C_ij = sum(min(i2counts[i].get(cat, 0), i2counts[j].get(cat, 0)) for cat in i2counts[i])
            bc_ij = 1.0 - ((2.0 * C_ij) / float(i2totals[i] + i2totals[j]))
            bc[i][j] = bc_ij
            bc[j][i] = bc_ij

    #################################################
    # Step 3: Print the matrix with sample names
    print("\t" + "\t".join(sample_names))
    for i in range(num_samples):
        row = [sample_names[i]] + [f"{bc[i][j]:.6f}" if i != j else "0.0" for j in range(num_samples)]
        print("\t".join(row))

if __name__ == "__main__":
    main()

