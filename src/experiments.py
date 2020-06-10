import os
os.system('cp helpers.py helpers.sage && sage --preparse helpers.sage')
os.system('rm helpers.sage && mv helpers.sage.py helpers_sage.py')
# os.system('sage --preparse helpers.sage')
# os.system('mv helpers.sage.py helpers_sage.py')
import helpers_sage
import importlib
importlib.reload(helpers_sage)
from helpers_sage import *

import random
from ast import literal_eval
from sage.rings.polynomial.pbori import BooleanPolynomialIdeal
from sympy import sympify

def prepare_ps(ps_orig):
    ps = {}
    ps['R'] = ps_orig.ring()
    ps['polys'] = []
    for s in ps_orig.parts():
        for p in s:
            ps['polys'].append(p)
    return ps


def solve_ps(ps):
    BPRm = ('P'+str(ps['R'].gens()).replace('(', '<').replace(')', '>')
            + ' := '+'BooleanPolynomialRing('+str(ps['R'].n_variables())
            + ', "'+magma_dict(o)+'");')
    Im = 'I := Ideal(' + str(ps['polys']) + ');'
    gbm = 'GroebnerBasis(I);'
    print('Attempting to compute the gb.')
    magma.eval(BPRm + Im + gbm).replace('\n', '')
    print('Attempting to obtain the variety.')
    return literal_eval(
        magma.eval('Variety(I)').replace('<', '(').replace('>', ')'))


def sboxes_compute_gb(sboxes):
    sboxes = [sboxes[i : i+12] for i in range(0, len(sboxes), 12)]
    sboxes_gb = []
    for sbox in sboxes:
        R = BooleanPolynomialRing(names=sbox[0].variables(),
                                  order='deglex(4),deglex(4)')
        gb = BooleanPolynomialIdeal(R, sbox).groebner_basis()
        sboxes_gb.append(gb[:4])
    return sboxes_gb


def substitute_vars(ps, v):
    ps_subs = []
    for p in ps:
        for var, val in v.items():
            p = sympify(str(p)).subs(str(var), str(val))
        ps_subs.append(R(str(p)))
    return ps_subs


def separate_lm(ps):
    v = {}
    for p in ps:
        v[p.lm()] = p.subs({p.lm(): 0})
    return v


# Set up the polynomial system.
r = 1
c = 1
n = 5
e = 4
o = 'lex'
state_size = r * c * e
sr = mq.SR(n, r, c, e, gf2=True, order=o)
for _ in range(2 ^ 10):
    key = sr.vector(random.choices(range(2), k=state_size))
    pt = sr.vector(random.choices(range(2), k=state_size))
    try:
        ct = sr(P=pt, K=key)
        break
    except ZeroDivisionError:
        continue
try:
    ct
except NameError:
    raise ValueError(
        'The polynomial system could not be created due to 0-inversions.')
ps_orig, _ = sr.polynomial_system(P=pt, C=ct)

R = ps_orig.ring()

w = {}
s = {}
round_key_vars = {}
eliminated_vars = []
ps_it = iter(ps_orig.parts())
for round_, key_schedule in zip(ps_it, ps_it):
    v = {}
    # sboxes_gb = sboxes_compute_gb(key_schedule[r*c*e :])
    sboxes_out_vars = {}
    for sbox in sboxes_compute_gb(key_schedule[r*c*e :]):
        sboxes_out_vars.update(separate_lm(sbox))
    eliminated_vars += list(sboxes_out_vars.keys())
    round_key_vars = substitute_vars(key_schedule[: r*c*e], sboxes_out_vars)
    round_key_vars = separate_lm(substitute_vars(round_key_vars, s))
    s = round_key_vars
    v.update(round_key_vars)

    # Express the round in the variables of the initial key.
    # sboxes_gb = sboxes_compute_gb(round_[r*c*e :])
    for sbox in sboxes_compute_gb(round_[r*c*e :]):
        v.update(separate_lm(substitute_vars(sbox, w)))
    eliminated_vars += list(w.keys()) + list(v.keys())
    polys = substitute_vars(round_[: r*c*e], v)
    w = separate_lm(polys)

R = R.remove_var(*eliminated_vars)

ps = {}
ps['R'] = R
ps['polys'] = polys

sr = mq.SR(n, r, c, e, gf2=True, order=o, allow_zero_inversions=True)
V = solve_ps(ps)
for v in V:
    print('Key valid:', ct == sr(P=pt, K=sr.vector(v[-state_size:])))
