"""Scalable AES and its polynomial systems."""

from __future__ import annotations

import itertools
from ast import literal_eval
from functools import reduce, wraps
from time import time
from typing import Dict

from brial import *
from sage.all import *
from sage.crypto.boolean_function import BooleanFunction as BoolFun
from sage.crypto.mq import sr
from sage.misc.flatten import flatten
from sage.misc.prandom import randint, randrange, sample, shuffle
from sage.parallel.decorate import parallel
from sage.rings.finite_rings.finite_field_constructor import GF
from sage.rings.polynomial import pbori
from sage.rings.polynomial.pbori import BooleanMonomial, BooleanPolynomial
from sage.rings.polynomial.pbori import BooleanPolynomialIdeal as BPIdeal
from sage.rings.polynomial.polynomial_ring_constructor import \
    BooleanPolynomialRing_constructor as BPRing
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing

from config import (BG, BRES, FC, FILE_OUTPUT, FR, KEY_LIMIT, NCPUS,
                    PRINT_DETAILS, PT_LIMIT, reload)

reload('config', 'BG', 'BRES', 'FC', 'FR')
reload('config', 'FILE_OUTPUT', 'KEY_LIMIT', 'PT_LIMIT', 'PRINT_DETAILS',
       'NCPUS')

time_log: Dict[str, float] = {}


def timed(log):
    def decorator(f):
        @wraps(f)
        def wrapper(*args, **kwargs):
            start = time()
            result = f(*args, **kwargs)
            log[f.__name__] = time() - start
            return result

        return wrapper

    return decorator


class Addict(dict):
    def __add__(self, b):
        return Addict(
            {k: self.get(k, 0) + b.get(k, 0)
             for k in set(self) | set(b)})

    def sort(self, rev=True):
        return Addict(
            [i for i in sorted(self.items(), key=lambda i: i[1], reverse=rev)])


def _par(function, data):
    return [item[1] for item in function(data)]


class PolynomialSystem():
    def __init__(self, **kwargs):
        self._prev_degs = None
        self._prev_hash = None
        self._prev_w_exp = None
        self._vars_freqs = [None]
        self._degs_freqs = [None]

        for k, v in kwargs.items():
            setattr(self, k, v)

    @timed(time_log)
    def _sat_variety(self, polys):
        from sage.sat.boolean_polynomials import solve

        if PRINT_DETAILS:
            print(f'{FC}Attempting to obtain the variety.{FR}')

        sol = solve(polys, s_threads=NCPUS)
        return [] if not sol else [
            [k[1] for k in sorted(key.items(), reverse=True)] for key in sol
        ]

    @timed(time_log)
    def _magma_variety(self, polys):
        from sage.interfaces.magma import magma

        MON_MAX = 10_000

        def mrep(s, d):
            return s if not d else mrep(s.replace(*d.popitem()), d)

        orders = {'lex': 'lex', 'deglex': 'glex', 'degrevlex': 'grevlex'}

        BPR_m = (
            f'P{mrep(f"{polys[0].ring().gens()}", {"(": "<", ")": ">"})} := '
            f'BooleanPolynomialRing({polys[0].ring().n_variables()}, '
            f'"{orders[self.order]}");\n\n')
        magma.eval(BPR_m)

        polys_m = []
        polys_txt = ''
        for poly, i in zip(polys, range(len(polys))):
            if not poly:
                continue

            mons = poly.monomials()
            mons = [mons[m:m + MON_MAX] for m in range(0, len(mons), MON_MAX)]

            magma.eval(f'p{i} := 0;\n')

            for chunk in mons:
                magma.eval(f'p{i} := p{i} + ' + ' + '.join(f'{m}'
                                                           for m in chunk))

            polys_m += [f'p{i}']

            if FILE_OUTPUT:
                polys_txt += f'p{i} := {poly};\n\n'

        if PRINT_DETAILS:
            print(f'{FC}Attempting to compute the gb.{FR}')

        gb = f'I := Ideal({polys_m});\n\n gb := GroebnerBasis(I);\n\n gb;\n'
        print(magma.eval(gb))

        if FILE_OUTPUT:
            with open('../out/magma.txt', 'w') as f:
                f.write(BPR_m + polys_txt + gb)

        if magma.eval(gb)[2] == '1':
            return []

        if PRINT_DETAILS:
            print(f'{FC}Attempting to obtain the variety.{FR}')

        return literal_eval(
            mrep(magma.eval('Variety(Ideal(gb))'), {
                '<': '[',
                '>': ']'
            }))

    @timed(time_log)
    def _keys(self, subs, variety):
        vars_txt = [f'{v}' for v in self.vars]
        org_key = self.org_key.list()
        keys = []
        for key in (v[-len(org_key):] for v in variety):
            if len(key) < len(org_key):
                for k, v in subs.items():
                    key.insert(vars_txt.index(f'{k}'), v)

            for pt, ct in zip(self.pt, self.ct):
                with sr.AllowZeroInversionsContext(self.aes):
                    if ct not in [
                            self.aes(P=pt, K=self.aes.vector(key)),
                            self.aes(P=pt, K=self.aes.vector(key[::-1]))
                    ]:
                        break
            else:
                keys += [key]

                if PRINT_DETAILS:
                    print(f'{BG}A valid key found.{BRES}', end='')

                    if org_key in [key, key[::-1]]:
                        print(' (This key matches the original key.)')
                    else:
                        print()

        return keys

    @timed(time_log)
    def _variety(self, polys, method='sat'):
        if method == 'magma':
            return self._magma_variety(polys)
        elif method == 'sat':
            return self._sat_variety(polys)
        else:
            raise ValueError('Unknown method type.')

    @timed(time_log)
    def subs(self, subs={}, polys=None):
        @parallel(ncpus=NCPUS)
        def adjust_poly(poly):
            return self.ring.remove_var(
                *[self.vars[vars_txt.index(f'{v}')]
                  for v in list(subs)])(poly.subs(subs))

        vars_txt = [f'{v}' for v in self.vars]
        polys = flatten(polys) if polys else flatten(self.polys)

        return _par(adjust_poly, polys)

    @timed(time_log)
    def guess_keys(self,
                   polys=None,
                   guess=0,
                   sort=True,
                   reverse=False,
                   degs=True,
                   w_exp=1,
                   method='sat'):
        @parallel(ncpus=NCPUS)
        def get_key(*guess):
            subs = dict(zip(vars_, guess))
            return self._keys(subs,
                              self._variety(self.subs(subs, polys), method))

        polys = flatten(polys) if polys else flatten(self.polys)

        if sort:
            vars_ = list(
                self.frequency(
                    degs=degs,
                    w_exp=w_exp,
                ).sort(not reverse))[:guess]
        else:
            vars_ = sample(self.vars, guess)

        start = time()
        result = [
            k
            for k in _par(get_key, list(itertools.product((0,
                                                           1), repeat=guess)))
            if k
        ][0]
        time_log['_variety_guess'] = time() - start
        return result

    @timed(time_log)
    def keys(self, polys=None, subs={}, method='sat'):
        polys = flatten(polys) if polys else flatten(self.polys)

        return self._keys(subs, self._variety(self.subs(subs, polys), method))

    @timed(time_log)
    def reduce(self, polys=None):
        @parallel(ncpus=NCPUS)
        def add_closest(p):
            closest_poly = 0
            prev_similarity = 0
            p_monomials = set(p.monomials())

            for poly in flatten(polys[1:]):
                if p == poly:
                    continue

                similarity = len(p_monomials.intersection(poly.monomials()))
                if similarity > prev_similarity:
                    closest_poly = poly
                    prev_similarity = similarity

            reduced_p = p + closest_poly

            return reduced_p if len(reduced_p) < len(p) else p

        if polys is None:
            polys = self.polys

        return _par(add_closest, polys[0])

    @timed(time_log)
    def frequency(self, target='vars', degs=True, w_exp=1, red=True):
        @parallel(ncpus=NCPUS)
        def vars_freq(p):
            vars_ = [
                Addict({k: 0
                        for k in p.variables()}) for _ in range(p.deg() + 1)
            ]

            degrees = [0] * (p.deg() + 1)

            for m in p.monomials():
                deg = m.deg()
                degrees[deg] += 1
                for v in m.variables():
                    vars_[deg][v] += weights[deg]

            if degs:
                return aggregate([
                    Addict({k: v // degrees[i]
                            for k, v in vars_[i].items()})
                    for i in range(1, len(degrees)) if degrees[i]
                ], True)

            return aggregate(vars_, True)

        @parallel(ncpus=NCPUS)
        def degs_freq(p):
            degs = Addict({k: 0 for k in range(p.deg() + 1)})
            for m in p.monomials():
                degs[m.deg()] += 1
            return degs

        def aggregate(data, red):
            return reduce(lambda a, b: a + b, data) if red else data

        polys_hash = hash(tuple(flatten(self.polys)))

        if target == 'vars':
            if (self._prev_degs == degs and self._prev_w_exp == w_exp
                    and self._prev_hash == polys_hash and self._vars_freqs[0]):
                return aggregate(self._vars_freqs[0], red)

            weights = [d**w_exp for d in range(len(self.vars) + 1)]

            dest_var = self._vars_freqs
            fun = vars_freq

        elif target == 'degs':
            if self._prev_hash == polys_hash and self._degs_freqs[0]:
                return aggregate(self._degs_freqs[0], red)

            dest_var = self._degs_freqs
            fun = degs_freq

        else:
            raise ValueError('Unknown target.')

        dest_var[0] = _par(fun, flatten(self.polys))
        self._prev_hash = polys_hash
        self._prev_degs = degs
        self._prev_w_exp = w_exp

        return aggregate(dest_var[0], red)


class AES(sr.SR_gf2):
    def __init__(self, n=1, r=1, c=1, e=4, star=False, **kwargs):
        super().__init__(n, r, c, e, star, gf2=True, order='lex', **kwargs)
        self.s_size = r * c * e

    @timed(time_log)
    def _ps_raw(self, n=1, similar=False):
        def generate_pt():
            if not ps_raw['pt']:
                return self.vector(
                    [randrange(0, 2) for i in range(self.s_size)])

            for _ in range(PT_LIMIT):
                if similar:
                    pt = ps_raw['pt'][0].list()
                    i = randint(0, self.s_size - 1)
                    pt[i] = 1 - pt[i]
                else:
                    pt = [randrange(0, 2) for i in range(self.s_size)]

                pt = self.vector(pt)

                if pt not in forbidden_pt and pt not in ps_raw['pt']:
                    return pt

            raise ValueError(
                'The polynomial system could not be created because too many '
                'polynomial systems were requested.')

        ps_raw = {'order': 'lex'}
        ps_raw['aes'] = self

        for _ in range(KEY_LIMIT):
            ps_raw['pt'] = []
            ps_raw['ct'] = []
            ps_raw['ps'] = []
            ps_raw['org_key'] = self.vector(
                [randrange(0, 2) for i in range(self.s_size)])
            forbidden_pt = []

            for _ in range(n):
                for _ in range(PT_LIMIT):
                    pt = generate_pt()

                    try:
                        ct = self(P=pt, K=ps_raw['org_key'])
                        ps, _ = self.polynomial_system(P=pt, C=ct)
                    except ZeroDivisionError:
                        forbidden_pt += [pt]
                        continue

                    ps_raw['pt'] += [pt]
                    ps_raw['ct'] += [ct]
                    ps_raw['ps'] += [ps]

                    break

                else:
                    break

            else:
                break

        else:
            raise ValueError(
                'The polynomial system could not be created due to too many '
                '0-inversions.')

        ps_raw['ring'] = ps.ring()
        ps_raw['vars'] = ps.ring().gens()

        return ps_raw

    @timed(time_log)
    def ps_key_vars(self, n=1, method='substitution', similar=False):
        def sboxes_gb(sboxes):
            return (BPIdeal(
                BPRing(names=sbox[0].variables(),
                       order=f'deglex({W_NUM}), deglex({W_NUM})'),
                sbox).groebner_basis()[:W_NUM]
                    for sbox in (sboxes[i:i + SBOX_OFFSET]
                                 for i in range(0, len(sboxes), SBOX_OFFSET)))

        def sep_lm(polys):
            return {f'{p.lm()}': p.subs({p.lm(): 0}) for p in polys}

        def sub_vars(polys, vars_):
            @parallel(ncpus=NCPUS)
            def substitute_variables(poly):
                return pbori.substitute_variables(ring, gens, poly)

            if not polys:
                return []
            else:
                gens = [
                    ring(vars_[f'{i}']) if f'{i}' in vars_ else ring(i)
                    for i in polys[0].ring().gens()
                ]

                return _par(substitute_variables, list(polys))

        @parallel(ncpus=NCPUS)
        def elim_aux_vars(ps):
            @parallel(ncpus=NCPUS)
            def trim_poly(poly):
                return ring.remove_var(*elim_vars)(poly)

            w_vars = {}
            s_vars = {}
            elim_vars = []
            ps_raw_it = iter(ps.parts())
            for r_polys, ks_polys in zip(ps_raw_it, ps_raw_it):
                vars_to_sub = {}
                x_vars = {}

                # Express the key schedule in the vars of the initial key.
                for sbox in sboxes_gb(ks_polys[self.s_size:]):
                    x_vars.update(sep_lm(sbox))

                elim_vars += list(x_vars.keys())
                s_vars = sep_lm(
                    sub_vars(sub_vars(ks_polys[:self.s_size], x_vars), s_vars))

                vars_to_sub.update(s_vars)

                # Express the round in the vars of the initial key.
                for sbox in sboxes_gb(r_polys[self.s_size:]):
                    vars_to_sub.update(sep_lm(sub_vars(sbox, w_vars)))

                elim_vars += list(w_vars.keys()) + list(vars_to_sub.keys())
                polys = sub_vars(r_polys[:self.s_size], vars_to_sub)
                w_vars = sep_lm(polys)

            return _par(trim_poly, polys)

        @parallel(ncpus=NCPUS)
        def anf(pt, ct):
            @parallel(ncpus=NCPUS)
            def poly_anf(i):
                def ct_vec(i):
                    with sr.AllowZeroInversionsContext(self):
                        return [
                            c[i][0] for c in (self(P=pt, K=self.vector(k))
                                              for k in itertools.product(
                                                  (0, 1), repeat=self.s_size))
                        ]

                return BoolFun(ct_vec(i)).algebraic_normal_form() + ct[i][0]

            return _par(poly_anf, list(range(self.s_size)))

        def fgb(poly_systems):
            import fgb_sage

            nonlocal ring
            R = PolynomialRing(GF(2), len(ring.variable_names()),
                               ', '.join(ring.variable_names()))
            ring = ring.remove_var(*ring.gens()[:-self.s_size])
            polys = [
                flatten(
                    fgb_sage.eliminate([R(p) for p in flatten(ps.parts())],
                                       R.gens()[:-self.s_size],
                                       matrix_bound=2**27,
                                       max_base=2**27,
                                       verbosity=0,
                                       threads=NCPUS).parts())
                for ps in poly_systems
            ]

            @parallel(ncpus=NCPUS)
            def adjust_polys(polys):
                @parallel(ncpus=NCPUS)
                def adjust_poly(poly):
                    return ring(poly)

                return _par(adjust_poly, polys)

            return _par(adjust_polys, polys)

        ps = self._ps_raw(n, similar)
        ring = ps['ring']

        if self.e == 8:
            W_NUM = 8
            SBOX_OFFSET = 24
        else:
            W_NUM = 4
            SBOX_OFFSET = 12

        if method == 'substitution':
            ps['polys'] = _par(elim_aux_vars, ps['ps'])
        elif method == 'ANF':
            ps['polys'] = _par(anf, list(zip(ps['pt'], ps['ct'])))
        elif method == 'fgb':
            ps['polys'] = fgb(ps['ps'])
        else:
            raise ValueError('Unknown method type.')

        ring = ps['polys'][0][0].ring()
        ps['ring'] = ring
        ps['vars'] = ring.gens()

        return PolynomialSystem(**ps)

    @timed(time_log)
    def ps_aux_vars(self, n=1, similar=False):
        ps = self._ps_raw(n, similar)
        ps['polys'] = [[p for ss in s.parts() for p in ss] for s in ps['ps']]

        return PolynomialSystem(**ps)
