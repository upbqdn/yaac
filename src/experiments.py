from sage.all import *
import sys
import random
from ast import literal_eval

from sage.crypto.mq import sr
from sage.interfaces.magma import magma
from sage.rings.polynomial.pbori import BooleanPolynomialIdeal as BPIdeal
from sage.rings.polynomial.polynomial_ring_constructor import \
    BooleanPolynomialRing_constructor as BPRing
from sage.rings.polynomial.pbori import substitute_variables

sys.setrecursionlimit(100_000)


class PS():
    def __init__(self, **kwargs):
        for k, v in kwargs.items():
            setattr(self, k, v)

    def variety(self):
        magma_dict = {'lex': 'lex', 'deglex': 'glex', 'degrevlex': 'grevlex'}
        BPRm = ('P' +
                str(self.ring.gens()).replace('(', '<').replace(')', '>') +
                ' := ' + 'BooleanPolynomialRing(' +
                str(self.ring.n_variables()) + ', "' + magma_dict[self.order] +
                '"); ')
        Im = 'I := Ideal(' + str(self.polys) + ');'
        gbm = 'GroebnerBasis(I);'
        print('Attempting to compute the gb.')
        magma.eval(BPRm + Im + gbm).replace('\n', '')
        print('Attempting to obtain the variety.')
        self.V = literal_eval(
            magma.eval('Variety(I)').replace('<', '(').replace('>', ')'))
        return self.V

    def keys(self):
        try:
            self.V
        except AttributeError:
            self.variety()
        finally:
            self._keys = [v[-len(list(self.key_orig)):] for v in self.V]
            return self._keys


class SR(sr.SR_gf2):
    def __init__(self, n=1, r=1, c=1, e=4, star=False, **kwargs):
        super().__init__(n, r, c, e, star, gf2=True, **kwargs)
        self.order = kwargs.get('order', 'lex')
        self.s_size = r * c * e

    def polynomial_system(self,
                          P=None,
                          K=None,
                          C=None,
                          aux_vars=False,
                          key_vars_only=False):
        if aux_vars and key_vars_only:
            raise ValueError(
                '"aux_vars" and "key_vars_only" cannot be used at the same '
                'time')
        elif key_vars_only:
            return self._ps_key_vars_only()
        elif aux_vars:
            return self._ps_aux_vars()
        else:
            return super().polynomial_system(P, K, C)

    def _ps_aux_vars(self):
        ps_raw = self._ps_raw()
        ps_raw['polys'] = []
        for s in ps_raw['ps'].parts():
            for p in s:
                ps_raw['polys'].append(p)
        return PS(**ps_raw)

    def _ps_raw(self):
        for _ in range(2**10):
            key = self.vector(random.choices(range(2), k=self.s_size))
            pt = self.vector(random.choices(range(2), k=self.s_size))
            try:
                ct = self(P=pt, K=key)
                break
            except ZeroDivisionError:
                continue
        try:
            ct
        except NameError:
            raise ValueError(
                'The polynomial system could not be created '
                'due to 0-inversions. Should you wish, give it another go.')
        ps, _ = self.polynomial_system(P=pt, C=ct)
        return {
            'ps': ps,
            'pt': pt,
            'ct': ct,
            'key_orig': key,
            'ring': ps.ring(),
            'order': self.order
        }

    def _ps_key_vars_only(self):
        def sboxes_gb(sboxes):
            return (BPIdeal(
                BPRing(names=sbox[0].variables(),
                       order='deglex(4), deglex(4)'),
                sbox).groebner_basis()[:4]
                    for sbox in (sboxes[i:i + 12]
                                 for i in range(0, len(sboxes), 12)))

        def separate_lm(polys):
            return dict((p.lm(), p.subs({p.lm(): 0})) for p in polys)

        def subs_vars(polys, vars_, ring):
            polys_subs = []
            for p in polys:
                # Substitute the variables using Python strings.
                p = str(p)
                for var, val in vars_.items():
                    p = p.replace(str(var), '(' + str(val) + ')')
                polys_subs.append(ring(p))

                # Substitute the variables using PolyBori.
                # gens = ring.gens()
                # p = ring(p)
                # for var, val in vars_.items():
                #     gens = [
                #         ring(val) if ring(var) == ring(i) else ring(i)
                #         for i in gens
                #     ]
                # polys_subs.append(substitute_variables(ring, gens, p))
            return polys_subs

        ps_raw = self._ps_raw()
        w_vars = {}
        s_vars = {}
        eliminated_vars = []
        ring = ps_raw['ring']
        ps_raw_it = iter(ps_raw['ps'].parts())
        for r_polys, ks_polys in zip(ps_raw_it, ps_raw_it):
            vars_to_subs = {}
            x_vars = {}
            # Express the key schedule in the variables of the initial key.
            for sbox in sboxes_gb(ks_polys[self.s_size:]):
                x_vars.update(separate_lm(sbox))
            eliminated_vars += list(x_vars.keys())
            s_vars = separate_lm(
                subs_vars(subs_vars(ks_polys[:self.s_size], x_vars, ring),
                          s_vars, ring))
            vars_to_subs.update(s_vars)
            # Express the round in the variables of the initial key.
            for sbox in sboxes_gb(r_polys[self.s_size:]):
                vars_to_subs.update(separate_lm(subs_vars(sbox, w_vars, ring)))
            eliminated_vars += list(w_vars.keys()) + list(vars_to_subs.keys())
            polys = subs_vars(r_polys[:self.s_size], vars_to_subs, ring)
            w_vars = separate_lm(polys)
        ps_raw['ring'] = ring.remove_var(*eliminated_vars)
        ps_raw['polys'] = polys
        return PS(**ps_raw)


r = 1
c = 2
n = 2
e = 4
order = 'lex'

rijndael = SR(n, r, c, e, order=order)
ps = rijndael.polynomial_system(key_vars_only=True, aux_vars=False)
with sr.AllowZeroInversionsContext(rijndael):
    for key in ps.keys():
        print('Key valid:', ps.ct == rijndael(P=ps.pt, K=rijndael.vector(key)))
