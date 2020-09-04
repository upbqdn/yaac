from sage.misc.flatten import flatten
from sage.misc.randstate import set_random_seed

from config import BRED, BRES, reload
from experiments import AES

set_random_seed()
reload('config', 'FC', 'FR', 'BG', 'BRED', 'BRES')
reload('experiments', 'AES')

aes = AES(n=2, r=1, c=2, e=4)
polys = aes.ps_key_vars(n=2, method='substitution')
keys = polys.guess_keys(polys=polys.reduce(), guess=2, w_exp=2, method='magma')

if not flatten(keys):
    print(f'{BRED} No valid keys found. {BRES}')
