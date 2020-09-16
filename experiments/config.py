import importlib
import sys
from functools import wraps
from multiprocessing import cpu_count
from time import perf_counter

from colorama import Back, Fore

FC = Fore.CYAN
FR = Fore.RESET
BG = Back.GREEN
BRED = Back.RED
BRES = Back.RESET

PRINT_DETAILS = False
NCPUS = cpu_count()

KEY_LIMIT = 100
PT_LIMIT = 10


def reload(module_name: str, *names: str):
    if module_name in sys.modules:
        importlib.reload(sys.modules[module_name])
    else:
        __import__(module_name, fromlist=names)
    for name in names:
        globals()[name] = getattr(sys.modules[module_name], name)


def timed(f):
    @wraps(f)
    def w(*args, **kwargs):
        start = perf_counter()
        res = f(*args, **kwargs)

        if 'log_t' in kwargs:
            kwargs['log_t'][f.__name__] = perf_counter() - start

        return res

    return w
