import argparse

import sage.all
from sage.misc.flatten import flatten
from sage.misc.randstate import set_random_seed
from sage.stats.basic_stats import mean

import saes
from config import BRED, BRES, FC, FR, reload
from saes import AES

seed = set_random_seed()

reload("config", "BRED", "BRES", "FC", "FR", "BG")
reload("saes", "AES")

parser = argparse.ArgumentParser()
parser.add_argument('-i', action='store_true')  # Dummy arg.
parser.add_argument('-n', type=int, default=1, choices=range(1, 11))
parser.add_argument('-r', type=int, default=2, choices=[1, 2, 4])
parser.add_argument('-c', type=int, default=4, choices=[1, 2, 4])
parser.add_argument('-e', type=int, default=4, choices=[4, 8])
args = parser.parse_args()

aes = AES(n=args.n, r=args.r, c=args.c, e=args.e)
print(f"{FC}Cipher: {aes}{FR}")

ps = aes.ps_key_vars()
print(f"{FC}The polynomial system is ready.{FR}")
print(f'{FC}Avg length of polys: '
      f'{round(mean([len(p) for p in flatten(ps.polys)]).n())}{FR}')

# keys = ps.guess_keys(guess=4, faugere=True, meth="magma")
keys = ps.keys(meth='magma')

mem = ps.mem
mem = f'{mem} MB' if mem < 1_000 else f'{round(mem / 1_000, 2)} GB'
print(f'{FC}Used memory: {mem}.{FR}')

print(*(f'{FC}Time of {k}: {v}{FR}' for k, v in ps.time_log().items()), sep='\n')

if not flatten(keys):
    print(f"{BRED}No valid keys found.{BRES}")
