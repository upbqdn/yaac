from sage.misc.randstate import set_random_seed

from config import BG, BRED, BRES, reload
from experiments import AES

set_random_seed()
reload('config', 'FC', 'FR', 'BG', 'BRED', 'BRES')
reload('experiments', 'AES')

r = 2
c = 1
n = 2
e = 4

aes = AES(n, r, c, e)
ps = aes.ps_key_vars(n=2, method='substitution')
keys = ps.keys(unique_polys_only=False, method='magma')
if not keys:
    print(f'{BRED} No valid keys found. {BRES}')

vf = ps.frequency(target='degrees', degrees=[], reduced=False)
