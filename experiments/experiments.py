from sage.misc.flatten import flatten
from sage.misc.randstate import set_random_seed
from sage.stats.basic_stats import mean

import saes
from config import BRED, BRES, FC, FR, reload
from saes import AES

seed = set_random_seed()

reload("config", "BRED", "BRES", "FC", "FR", "BG")
reload("saes", "AES")

aes = AES(n=3, r=2, c=2, e=4)
print(f"{FC}Cipher: {aes}{FR}")

ps = aes.ps_key_vars()
print(f"{FC}The polynomial system is ready.{FR}")
print(f'{FC}Avg length of polys: '
      f'{mean([len(p) for p in flatten(ps.polys)]).n()}{FR}')

keys = ps.keys(faugere=True, meth="magma")

if not flatten(keys):
    print(f"{BRED}No valid keys found.{BRES}")
