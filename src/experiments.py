from sage.all import *
import random
from ast import literal_eval

from sage.crypto.mq import sr
from sage.interfaces.magma import magma
from sage.rings.polynomial.pbori import BooleanPolynomialIdeal
from sage.rings.polynomial.polynomial_ring_constructor import \
    BooleanPolynomialRing_constructor as BooleanPolynomialRing
from sympy import sympify


class PS():
    def __init__(self, **kwargs):
        for k, v in kwargs.items():
            setattr(self, k, v)

    def variety(self):
        magma_dict = {'lex': 'lex', 'deglex': 'glex', 'degrevlex': 'grevlex'}
        BPRm = ('P' + str(self.R.gens()).replace('(', '<').replace(')', '>') +
                ' := ' + 'BooleanPolynomialRing(' + str(self.R.n_variables()) +
                ', "' + magma_dict[self.order] + '"); ')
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
            self.keys = [v[-len(list(self.key_orig)):] for v in self.V]


class SR(sr.SR_gf2):
    def __init__(self, n=1, r=1, c=1, e=4, star=False, **kwargs):
        super().__init__(n, r, c, e, star, gf2=True, **kwargs)
        self.order = kwargs.get('order', 'lex')
        self.state_bit_size = r * c * e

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
            key = self.vector(random.choices(range(2), k=self.state_bit_size))
            pt = self.vector(random.choices(range(2), k=self.state_bit_size))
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
            'R': ps.ring(),
            'order': self.order
        }

    def _ps_key_vars_only(self, ):
        def sboxes_compute_gb(sboxes):
            sboxes = [sboxes[i:i + 12] for i in range(0, len(sboxes), 12)]
            sboxes_gb = []
            for sbox in sboxes:
                R = BooleanPolynomialRing(names=sbox[0].variables(),
                                          order='deglex(4), deglex(4)')
                gb = BooleanPolynomialIdeal(R, sbox).groebner_basis()
                sboxes_gb.append(gb[:4])
            return sboxes_gb

        def separate_lm(ps):
            v = {}
            for p in ps:
                v[p.lm()] = p.subs({p.lm(): 0})
            return v

        def substitute_vars(ps, v, R):
            ps_subs = []
            for p in ps:
                for var, val in v.items():
                    p = sympify(str(p)).subs(str(var), str(val))
                ps_subs.append(R(str(p)))
            return ps_subs

        ps_raw = self._ps_raw()
        w = {}
        s = {}
        round_key_vars_only = {}
        eliminated_vars = []
        ps_raw_it = iter(ps_raw['ps'].parts())
        for round_, key_schedule in zip(ps_raw_it, ps_raw_it):
            v = {}
            sboxes_out_vars = {}
            # Express the key schedule in the variables of the initial key.
            for sbox in sboxes_compute_gb(key_schedule[self.state_bit_size:]):
                sboxes_out_vars.update(separate_lm(sbox))
            eliminated_vars += list(sboxes_out_vars.keys())
            round_key_vars_only = substitute_vars(
                key_schedule[:self.state_bit_size], sboxes_out_vars,
                ps_raw['R'])
            round_key_vars_only = separate_lm(
                substitute_vars(round_key_vars_only, s, ps_raw['R']))
            s = round_key_vars_only
            v.update(round_key_vars_only)
            # Express the round in the variables of the initial key.
            for sbox in sboxes_compute_gb(round_[self.state_bit_size:]):
                v.update(separate_lm(substitute_vars(sbox, w, ps_raw['R'])))
            eliminated_vars += list(w.keys()) + list(v.keys())
            polys = substitute_vars(round_[:self.state_bit_size], v,
                                    ps_raw['R'])
            w = separate_lm(polys)
        ps_raw['R'] = ps_raw['R'].remove_var(*eliminated_vars)
        ps_raw['polys'] = polys
        return PS(**ps_raw)


r = 1
c = 1
n = 1
e = 4
order = 'lex'

rijndael = SR(n, r, c, e, order=order)
ps = rijndael.polynomial_system(key_vars_only=True, aux_vars=False)
keys = ps.keys()
with sr.AllowZeroInversionsContext(rijndael):
    for key in ps.keys:
        print('Key valid:', ps.ct == rijndael(P=ps.pt, K=rijndael.vector(key)))
