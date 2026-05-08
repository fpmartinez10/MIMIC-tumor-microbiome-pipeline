#!/usr/bin/env python
import os
import sys
import argparse
import math

def shannons_alpha(p):
    h = []
    for i in p:
        h.append(i * math.log(i))
    return -1 * sum(h)

def berger_parkers_alpha(p):
    return max(p)

def simpsons_alpha(D):
    return 1 - D

def inverse_simpsons_alpha(D):
    return 1 / D

def fishers_alpha(N, S):
    from scipy.optimize import fsolve
    
    def eqn_output(a):
        return a * math.log(1 + N / a) - S
    
    fish = fsolve(eqn_output, 1)
    return fish[0]

def calculate_alpha_diversity(abundances, alpha_type):
    N = sum(abundances)
    S = len(abundances)
    p = [i / N for i in abundances if i != 0]
    D = sum(i * (i - 1) for i in abundances) / (N * (N - 1))

    if alpha_type == 'Sh':
        return shannons_alpha(p)
    elif alpha_type == 'BP':
        return berger_parkers_alpha(p)
    elif alpha_type == 'Si':
        return simpsons_alpha(D)
    elif alpha_type == 'ISi':
        return inverse_simpsons_alpha(D)
    elif alpha_type == 'F':
        return fishers_alpha(N, S)
    else:
        raise ValueError("Not a supported alpha")

def main():
    parser = argparse.ArgumentParser(description='Pick an alpha diversity.')
    parser.add_argument('-f', '--filename', dest='filename', help='Combined Bracken file with abundance estimates')
    parser.add_argument('-a', '--alpha', dest='value', default='Sh', type=str, help='Type of alpha diversity to calculate: Sh, BP, Si, ISi, F. Default = Sh')
    args = parser.parse_args()

    with open(args.filename) as f:
        header = f.readline().strip().split('\t')
        sample_names = [header[i].split('_bracken_report')[0] for i in range(3, len(header), 2)]
        num_samples = len(sample_names)

        sample_abundances = [[] for _ in range(num_samples)]

        for line in f:
            parts = line.strip().split('\t')
            for i in range(num_samples):
                sample_abundances[i].append(float(parts[3 + 2 * i]))

    results = []
    for i, abundances in enumerate(sample_abundances):
        alpha_value = calculate_alpha_diversity(abundances, args.value)
        results.append(f"{sample_names[i]} {args.value} diversity: {alpha_value}")

    for result in results:
        print(result)

if __name__ == "__main__":
    main()

