from __future__ import annotations

import itertools
from multiprocessing import cpu_count
from typing import Dict, List

from brial import *
from sage.all import *
from sage.crypto.boolean_function import BooleanFunction
from sage.crypto.mq import sr
from sage.misc.flatten import flatten
from sage.misc.prandom import randrange as rrange
from sage.misc.randstate import set_random_seed
from sage.parallel.decorate import parallel
from sage.rings.finite_rings.finite_field_constructor import GF
from sage.rings.polynomial import pbori
from sage.rings.polynomial.pbori import BooleanMonomial, BooleanPolynomial
from sage.rings.polynomial.pbori import BooleanPolynomialIdeal as BPIdeal
from sage.rings.polynomial.polynomial_ring_constructor import \
    BooleanPolynomialRing_constructor as BPRing
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing

from config import BG, BRED, BRES, FC, FR, reload
from experiments import AES

set_random_seed()
reload('config', 'FC', 'FR', 'BG', 'BRED', 'BRES')
reload('experiments', 'AES')

r = 2
c = 1
n = 3
e = 4

aes = AES(n, r, c, e)
ps = aes.ps_key_vars(n=2, method='substitution')
valid_keys = []
for key in ps.keys(unique_polys_only=False, method='magma'):
    for pt, ct in zip(ps.pt, ps.ct):
        with sr.AllowZeroInversionsContext(aes):
            if aes(P=pt, K=aes.vector(key)) != ct != aes(
                    P=pt, K=aes.vector(key[::-1])):
                break
    else:
        valid_keys += [key]
        print(f'{BG} A valid key found. {BRES}', end='')
        if key == ps.key_orig.list() or key[::-1] == ps.key_orig.list():
            print(' (This key matches the original key.)')
        else:
            print()

if not valid_keys:
    print(f'{BRED} No valid keys found. {BRES}')

print('Starting to count the indeterminates.')
f = ps.vars_freq()
