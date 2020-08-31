from __future__ import annotations

import itertools
from ast import literal_eval
from functools import reduce

from brial import *
from sage.all import *
from sage.crypto.boolean_function import BooleanFunction
from sage.crypto.mq import sr
from sage.misc.flatten import flatten
from sage.misc.prandom import randrange as rrange
from sage.parallel.decorate import parallel
from sage.rings.finite_rings.finite_field_constructor import GF
from sage.rings.polynomial import pbori
from sage.rings.polynomial.pbori import BooleanMonomial, BooleanPolynomial
from sage.rings.polynomial.pbori import BooleanPolynomialIdeal as BPIdeal
from sage.rings.polynomial.polynomial_ring_constructor import \
    BooleanPolynomialRing_constructor as BPRing
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing

from config import BG, BRES, FC, FR, NCPUS, PRINT_DETAILS, reload

reload('config', 'FC', 'FR', 'BG', 'BRED', 'BRES')
reload('config', 'PRINT_DETAILS', 'NCPUS')


class Addict(dict):
    def __add__(self, other):
        return Addict({
            k: self.get(k, 0) + other.get(k, 0)
            for k in set(self) | set(other)
        })

    def sort(self, reverse=True):
        return Addict([
            i
            for i in sorted(self.items(), key=lambda i: i[1], reverse=reverse)
        ])


def _in_parallel(function, data):
    return [item[1] for item in function(data)]


class PolynomialSystem():
    def __init__(self, **kwargs):
        self._prev_degs = None
        self._prev_polys_hash = None
        self._vars_freqs = [None]
        self._degs_freqs = [None]
        self._keys = None
        for k, v in kwargs.items():
            setattr(self, k, v)

    def _sat_variety(self, polys):
        from sage.sat.boolean_polynomials import solve
        if PRINT_DETAILS:
            print(f'{FC} Attempting to obtain the variety. {FR}')
        return [[k[1] for k in sorted(key.items(), reverse=True)]
                for key in solve(polys, s_threads=NCPUS)]

    def _magma_variety(self, polys):
        def mrep(s, d):
            return s if not d else mrep(s.replace(*d.popitem()), d)

        text_output = True
        from sage.interfaces.magma import magma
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
            monomials = poly.monomials()
            p_a = ' + '.join(f'{m}' for m in monomials[:len(monomials) // 2])
            p_b = ' + '.join(f'{m}' for m in monomials[len(monomials) // 2:])
            if p_a:
                magma.eval(f'p_a{i} := {p_a};\n')
                magma.eval(f'p_b{i} := {p_b};\n')
                magma.eval(f'p{i} := p_a{i} + p_b{i};\n')
            else:
                magma.eval(f'p{i} := {p_b};\n')
            polys_m += [f'p{i}']
            if text_output:
                polys_txt += f'p{i} := {poly};\n\n'
        if PRINT_DETAILS:
            print(f'{FC} Attempting to compute the gb. {FR}')
        I_m = f'I := Ideal({polys_m});\n\n' 'GroebnerBasis(I);\n'
        if text_output:
            with open('../out/magma.txt', 'w') as f:
                f.write(BPR_m + polys_txt + I_m)
        # TODO add the check if 'gb' contains '1'
        self.gb = magma.eval(I_m)
        if PRINT_DETAILS:
            print(f'{FC} Attempting to obtain the variety. {FR}')
        return literal_eval(
            mrep(magma.eval('Variety(I)'), {
                '<': '[',
                '>': ']'
            }))

    def subs(self, subs={}):
        @parallel(ncpus=NCPUS)
        def adjust_poly(poly):
            ring = self.ring.remove_var(
                *[self.vars[vars_.index(f'{v}')] for v in list(subs)])
            poly = poly.subs(subs)
            return ring(poly)

        vars_ = [f'{v}' for v in self.vars]
        return _in_parallel(adjust_poly, flatten(self.polys))

    def keys(self, uniq_p=False, guess_f=0, guess_l=0, subs={}, meth='sat'):
        vars_ = [f'{v}' for v in self.vars]
        polys = self.subs(subs)
        if uniq_p:
            polys = set(polys)

        if meth == 'magma':
            self.V = self._magma_variety(polys)
        elif meth == 'sat':
            self.V = self._sat_variety(polys)
        else:
            raise ValueError('Unknown meth type.')

        org_key = self.org_key.list()
        keys = []
        for key in (v[-len(org_key):] for v in self.V):
            if len(key) < len(org_key):
                for k, v in subs.items():
                    key.insert(vars_.index(f'{k}'), v)
            for pt, ct in zip(self.pt, self.ct):
                with sr.AllowZeroInversionsContext(self.aes):
                    if ct != self.aes(P=pt, K=self.aes.vector(key)):
                        break
            else:
                keys += [key]
                if PRINT_DETAILS:
                    print(f'{BG} A valid key found. {BRES}', end='')
                    if org_key == key:
                        print(' (This key matches the original key.)')
                    else:
                        print()
        return keys

    def frequency(self, polys=[], target='vars', degs=[], reduced=True):
        @parallel(ncpus=NCPUS)
        def vars_freq(p):
            vars_ = Addict({k: 0 for k in p.variables()})
            for m in p.monomials():
                if not degs or m.deg() in degs:
                    for v in m.variables():
                        vars_[v] += 1
            return vars_

        @parallel(ncpus=NCPUS)
        def degs_freq(p):
            degs = Addict({k: 0 for k in range(p.deg() + 1)})
            for m in p.monomials():
                degs[m.deg()] += 1
            return degs

        def aggregate(data, reduced):
            return reduce(lambda a, b: a + b, data) if reduced else data

        if not polys:
            polys = flatten(self.polys)
        if target == 'vars':
            if (self._prev_degs == degs
                    and self._prev_polys_hash == hash(tuple(polys))):
                return aggregate(self._vars_freqs[0], reduced)
            dest_var = self._vars_freqs
            fun = vars_freq
        elif target == 'degs':
            if self._prev_polys_hash == hash(tuple(polys)):
                return aggregate(self._degs_freqs[0], reduced)
            dest_var = self._degs_freqs
            fun = degs_freq
        else:
            raise ValueError('Unknown target.')
        dest_var[0] = _in_parallel(fun, polys)
        self._prev_polys_hash = hash(tuple(polys))
        self._prev_degs = degs
        return aggregate(dest_var[0], reduced)


class AES(sr.SR_gf2):
    def __init__(self, n=1, r=1, c=1, e=4, star=False, **kwargs):
        super().__init__(n, r, c, e, star, gf2=True, order='lex', **kwargs)
        self.s_size = r * c * e

    def _ps_raw(self, n=1):
        ps_raw = {'order': 'lex'}
        ps_raw['aes'] = self
        for _ in range(2**7):
            ps_raw['pt'] = []
            ps_raw['ct'] = []
            ps_raw['ps'] = []
            ps_raw['org_key'] = self.vector(
                [rrange(0, 2) for i in range(self.s_size)])
            for _ in range(n):
                for _ in range(2**7):
                    pt = self.vector(
                        [rrange(0, 2) for i in range(self.s_size)])
                    if pt in ps_raw['pt']:
                        continue
                    try:
                        ct = self(P=pt, K=ps_raw['org_key'])
                        ps, _ = self.polynomial_system(P=pt, C=ct)
                        ps_raw['pt'] += [pt]
                        ps_raw['ct'] += [ct]
                        ps_raw['ps'] += [ps]
                        break
                    except ZeroDivisionError:
                        continue
                else:
                    break
            else:
                break
        else:
            raise ValueError(
                'The polynomial system could not be created either due to too '
                'many 0-inversions, or you are requesting too many polynomial '
                'systems.')
        ps_raw['ring'] = ps.ring()
        ps_raw['vars'] = ps.ring().gens()
        return ps_raw

    def ps_key_vars(self, n=1, method='substitution'):
        def sboxes_gb(sboxes):
            return (BPIdeal(
                BPRing(names=sbox[0].variables(),
                       order='deglex(4), deglex(4)'),
                sbox).groebner_basis()[:4]
                    for sbox in (sboxes[i:i + 12]
                                 for i in range(0, len(sboxes), 12)))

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
                return _in_parallel(substitute_variables, list(polys))

        @parallel(ncpus=NCPUS)
        def elim_aux_vars(ps):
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

            @parallel(ncpus=NCPUS)
            def trim_poly(poly):
                nonlocal ring
                ring = ring.remove_var(*elim_vars)
                return ring(poly)

            return _in_parallel(trim_poly, polys)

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

                return BooleanFunction(
                    ct_vec(i)).algebraic_normal_form() + ct[i][0]

            return _in_parallel(poly_anf, list(range(self.s_size)))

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

                return _in_parallel(adjust_poly, polys)

            return _in_parallel(adjust_polys, polys)

        ps = self._ps_raw(n)
        ring = ps['ring']
        if method == 'substitution':
            ps['polys'] = _in_parallel(elim_aux_vars, ps['ps'])
        elif method == 'ANF':
            ps['polys'] = _in_parallel(anf, list(zip(ps['pt'], ps['ct'])))
        elif method == 'fgb':
            ps['polys'] = fgb(ps['ps'])
        ring = ps['polys'][0][0].ring()
        ps['ring'] = ring
        ps['vars'] = ring.gens()
        return PolynomialSystem(**ps)

    def ps_aux_vars(self, n=1):
        ps = self._ps_raw(n)
        ps['polys'] = [[p for ss in s.parts() for p in ss] for s in ps['ps']]
        return PolynomialSystem(**ps)
