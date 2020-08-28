from sage.crypto.mq import sr
from sage.misc.randstate import set_random_seed

from config import BG, BRED, BRES, reload
from experiments import AES

set_random_seed()
reload('config', 'FC', 'FR', 'BG', 'BRED', 'BRES')
reload('experiments', 'AES')

r = 2
c = 2
n = 2
e = 4

aes = AES(n, r, c, e)
ps = aes.ps_key_vars(n=1, method='substitution')
valid_keys = []
# for key in ps.keys(unique_polys_only=False, method='magma'):
#     for pt, ct in zip(ps.pt, ps.ct):
#         with sr.AllowZeroInversionsContext(aes):
#             if aes(P=pt, K=aes.vector(key)) != ct != aes(
#                     P=pt, K=aes.vector(key[::-1])):
#                 break
#     else:
#         valid_keys += [key]
#         print(f'{BG} A valid key found. {BRES}', end='')
#         if key == ps.key_orig.list() or key[::-1] == ps.key_orig.list():
#             print(' (This key matches the original key.)')
#         else:
#             print()

# if not valid_keys:
#     print(f'{BRED} No valid keys found. {BRES}')

vf = ps.frequency(target='degrees', degrees=[], reduced=False)
