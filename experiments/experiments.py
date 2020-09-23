from datetime import timedelta

from sage.misc.flatten import flatten
from sage.misc.randstate import set_random_seed

import saes
from config import BRED, BRES, FC, FR, reload
from saes import AES

set_random_seed()
reload('config', 'BRED', 'BRES', 'FC', 'FR', 'BG')
reload('saes', 'AES')

aes = AES(n=1, r=2, c=2, e=4)
print(f'{FC}Cipher: {aes}{FR}')

ps = aes.ps_red(ps_n=10)
print(f'{FC}The polynomial system is ready.{FR}')

keys = ps.guess_keys(guess=5, degs=False, w_exp=2, meth='magma')
# keys = ps.keys(meth='magma')

if not flatten(keys):
    print(f'{BRED}No valid keys found.{BRES}')

time_log = {i: f'{timedelta(seconds=saes.time_log[i])}' for i in saes.time_log}
