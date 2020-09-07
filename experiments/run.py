from sage.misc.flatten import flatten
from sage.misc.randstate import set_random_seed

from config import BRED, BRES, reload
from experiments import AES

set_random_seed()
reload('config', 'FC', 'FR', 'BG', 'BRED', 'BRES')
reload('experiments', 'AES')

aes = AES(n=1, r=4, c=4, e=4)
ps = aes.ps_key_vars(n=2, method='substitution')
# keys = ps.guess_keys(polys=ps.reduce(), guess=4, w_exp=2, method='magma')
keys = ps.keys(polys=ps.reduce(), method='magma')

if not flatten(keys):
    print(f'{BRED} No valid keys found. {BRES}')
