"""This Python script calculates various alpha diversity indices for a given 
sample based on its species abundance data provided by Bracken. 
The user can choose from several diversity indexes: Shannon's diversity, 
Berger-Parker's dominance, Simpson's index, Inverse Simpson, and Fisher's alpha."""

#!/usr/bin/env python
import os, sys, argparse
import math

def shannons_alpha(p):
    # Shannon's diversity: -sum(pi ln(pi))
    h = []
    for i in p:
        h.append(i * math.log(i))
    print("Shannon's diversity: %s" %(-1 *sum(h)))
    return (-1 *sum(h))

def berger_parkers_alpha(p):
    # Berger-Parker's diversity: max(pi)
    print("Berger-parker's diversity: %s" %max(p))
    return max(p)

def simpsons_alpha(D):
    # Simpson's index of diversity = 1 - D
    # D = (sum ni(ni-1)) / (N*(N-1))
    print("Simpson's index of diversity: %s" %(1-D))
    return 1-D

def inverse_simpsons_alpha(D):
    # Simpson's Reciprocal Index: 1/D
    print("Simpson's Reciprocal Index: %s" %(1/D))
    return 1/D

def fishers_alpha():    
    global np
    import numpy as np
    from scipy.optimize import fsolve
    
    fish = fsolve(eqn_output, 1)
    print("Fisher's index: %s" %fish[0])
    return fish

def eqn_output(a):
    return a * np.log(1+N_f/a) - S_f

# Main method
def main():
    # get arguments
    parser = argparse.ArgumentParser(description='Pick an alpha diversity.')
    parser.add_argument('-s','--sample', dest='sample', help='Sample name for Bracken report')
    parser.add_argument('-a','--alpha',dest='value',default='Sh',type=str,  help='Type of alpha diversity to calculate: Sh, BP, Si, ISi, F (default = Sh)')
    args = parser.parse_args()

    # Build the file path based on the sample name
    bracken_file = f"../DNA_Kraken_Standard_DB/{args.sample}_DNA_Standard_DB/{args.sample}__StandardDB_bracken_restrictive_trimmed_report.txt"
    
    if not os.path.exists(bracken_file):
        print(f"Error: Bracken report for sample '{args.sample}' not found at {bracken_file}")
        sys.exit(1)

    f = open(bracken_file)
    
    f.readline()  # skip header
    n = []
    # read in the file
    for line in f:
        ind_abund = line.split('\t')[5]  # finds the abundance estimate
        n.append(float(ind_abund)) 
    
    f.close()
    
    # calculations
    N = sum(n)  # total number of individuals
    S = len(n)  # total number of species
    p = []  # store pi's
    D = 0
    for i in n:  # go through each species
        if i != 0:  # there should not be any zeros
            p.append(i / N)  # pi is the ni/N
            D += i * (i - 1)
    
    D = D / (N * (N - 1))
    
    # find the indicated alpha
    if args.value == 'Sh':  # calculate Shannon's diversity
        shannons_alpha(p)
    elif args.value == 'BP':  # calculate Berger-Parker's dominance index
        berger_parkers_alpha(p)
    elif args.value == 'Si':  # calculate Simpson's alpha 
        simpsons_alpha(D)
    elif args.value == 'ISi':  # calculate Inverse Simpson's alpha 
        inverse_simpsons_alpha(D)
    elif args.value == 'F':  # calculate Fisher's alpha
        print("Fisher's alpha...loading")
        global N_f
        N_f = sum(n)
        global S_f
        S_f = len(n)
        fishers_alpha()
    else:
        print("Not a supported alpha")

if __name__ == "__main__":
    main()

