from sage.misc.randstate import set_random_seed

from config import BRED, BRES, reload
from experiments import AES

set_random_seed()
reload('config', 'FC', 'FR', 'BG', 'BRED', 'BRES')
reload('experiments', 'AES')

r = 1
c = 1
n = 1
e = 4

aes = AES(n, r, c, e)
# ps = aes.ps_aux_vars()
# ps.keys(meth='sat')
ps = aes.ps_key_vars(n=2, method='substitution')
keys = ps.keys(meth='sat', subs={'k000': ps.org_key.list()[0], ps.vars[1]: ps.org_key.list()[1]})
if not keys:
    print(f'{BRED} No valid keys found. {BRES}')

vf = ps.frequency(target='vars', degs=[], reduced=False)
