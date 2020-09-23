import importlib
import sys
from multiprocessing import cpu_count

from colorama import Back, Fore

FC = Fore.CYAN
FR = Fore.RESET
BG = Back.GREEN
BRED = Back.RED
BRES = Back.RESET

PRINT_DETAILS = True
FILE_OUTPUT = False
# NCPUS = cpu_count()
NCPUS = 24

KEY_LIMIT = 100
PT_LIMIT = 10


def reload(module_name: str, *names: str):
    if module_name in sys.modules:
        importlib.reload(sys.modules[module_name])
    else:
        __import__(module_name, fromlist=names)
    for name in names:
        globals()[name] = getattr(sys.modules[module_name], name)
