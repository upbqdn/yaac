from sage.misc.flatten import flatten
from sage.misc.randstate import set_random_seed

from config import BRED, BRES, reload
from experiments import AES

set_random_seed()
reload('config', 'FC', 'FR', 'BG', 'BRED', 'BRES')
reload('experiments', 'AES')

r = 4
c = 4
n = 1
e = 4

aes = AES(n, r, c, e)
ps = aes.ps_key_vars(n=10, method='substitution')

# keys = ps.keys(method='magma',
#                subs={
#                    'k000': ps.org_key.list()[0],
#                    ps.vars[1]: ps.org_key.list()[1]
#                })

# keys = ps.keys(method='magma', guess=1, w_exp=2, red=True)

keys = ps.keys(polys=ps.reduce(), method='magma')

if not flatten(keys):
    print(f'{BRED} No valid keys found. {BRES}')
