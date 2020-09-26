from sage.misc.flatten import flatten
from sage.misc.randstate import set_random_seed
from sage.stats.basic_stats import mean

import saes
from config import BRED, BRES, FC, FR, reload
from saes import AES

seed = set_random_seed()

reload('config', 'BRED', 'BRES', 'FC', 'FR', 'BG')
reload('saes', 'AES')

a = AES()
k = a.gen_key()

aes = AES(n=1, r=2, c=2, e=4)
print(f'{FC}Cipher: {aes}{FR}')

ps = aes.ps_red(ps_n=1, ps_lim=10)
print(f'{FC}The polynomial system is ready.{FR}')
print(f'{FC}Avg length of polys: {mean([len(p) for p in ps.polys]).n()}{FR}')

# psn = aes.ps_key_vars(key=ps.org_key)

# b = ps.key_bits(meth='magma', guess=4)
# print('going to subs')

# k = psn.keys(meth='magma', subs=b[0])

keys = ps.guess_keys(guess=0, degs=True, w_exp=2, meth='sat')
# keys = ps.keys(meth='magma')

if not flatten(keys):
    print(f'{BRED}No valid keys found.{BRES}')
