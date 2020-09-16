from sage.misc.flatten import flatten
from sage.misc.randstate import set_random_seed

from config import BRED, BRES, FC, FR, reload
from saes import AES

set_random_seed()
reload('config', 'BRED', 'BRES', 'FC', 'FR', 'BG')
reload('saes', 'AES')

aes = AES(n=1, r=1, c=2, e=8)
print(aes)

ps = aes.ps_key_vars(n=3, method='substitution', similar=True)
print(f'{FC}The polynomial system has been generated.{FR}')
polys = ps.reduce()
print(f'{FC}The polynomial system has been reduced.{FR}')
keys = ps.guess_keys(polys=polys, guess=1, w_exp=2, method='magma')
# keys = ps.keys(polys=ps.reduce(), method='magma')

if not flatten(keys):
    print(f'{BRED}No valid keys found.{BRES}')
