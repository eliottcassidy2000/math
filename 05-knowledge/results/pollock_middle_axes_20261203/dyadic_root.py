"""Generate and certify the little-endian residue used by the exponent sieve."""
import argparse
from pathlib import Path

try:
    from gmpy2 import mpz as integer
except ImportError:
    integer = int


def root(c,bits):
    x = v = integer(1)
    m = 1
    while m < bits:
        m = min(2*m,bits)
        mask = (integer(1)<<m)-1
        x = (x-v*(2*x**3+x-3*c)) & mask
        v = v*(2-(6*x*x+1)*v) & mask
    assert (2*x**3+x-3*c) % (integer(1)<<bits) == 0
    return x


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('c',type=int,choices=(1,7))
    p.add_argument('last',type=int)
    p.add_argument('file',type=Path)
    args = p.parse_args()
    count = (args.last//3+40)//8+1
    x = root(args.c,count*8)
    args.file.write_bytes(int(x).to_bytes(count,'little'))
