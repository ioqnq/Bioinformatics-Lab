'''
Calculate transition matrix for each model and integrate the two matrices into one logarithmic matrix.

s0 = ACGTATCGATTCGATATCATACACGTAT
s1 = ACGTAATCCTATCTTACTATTCTACTCAGTCCC

Tr+ft = counts(D+ft)/counts(N+f)
Tr-ft = counts(D-ft)/counts(N-f)

LLM = log2 (observed/expected) = log2(p_i+1,j+1/b_i+1,j+1)
'''

import numpy as np
import pandas as pd

s0 = "ACGTATCGATTCGATATCATACACGTAT"
s1 = "ACGTAATCCTATCTTACTATTCTACTCAGTCCC"

bases = ['A', 'C', 'G', 'T']


def compute_transition_matrix(seq):
    # D_ft+ count
    dino_counts = pd.DataFrame(0.0, index=bases, columns=bases)
    # N_f+ count
    mono_counts = pd.Series(0.0, index=bases)

    for f, t in zip(seq[:-1], seq[1:]):
        dino_counts.loc[f, t] += 1
        mono_counts[f] += 1

    # Tr_ft = counts(D_ft) / counts(N_f)
    tr_matrix = dino_counts.div(mono_counts, axis=0).fillna(0.0)
    return tr_matrix


# transition matrices (+/-)
tr_plus = compute_transition_matrix(s0)
tr_minus = compute_transition_matrix(s1)

# 2. log-Likelihood Matrix (LLM) = log2(Tr+ / Tr-)
with np.errstate(divide='ignore', invalid='ignore'):
    llm = np.log2(tr_plus / tr_minus)

print("Transition Matrix (Tr+)")
print(tr_plus.round(2))

print("\nTransition Matrix (Tr-)")
print(tr_minus.round(2))

print("\nIntegrated Log-Likelihood Matrix")
print(llm.round(2))

