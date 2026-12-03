"""Direct exact validation of the deterministic sample of compressed certificates."""
from pathlib import Path
from sys import argv

try:
    from gmpy2 import mpz as integer
except ImportError:
    integer = int

c, last = map(int,argv[1:3])
data = Path(argv[3]).read_bytes()
root = integer(int.from_bytes(data,'little'))
assert 2*root**3+root-3*c & ((integer(1)<<(8*len(data)))-1) == 0
observed = set()
for line in Path(argv[4]).read_text().splitlines():
    k,a,q,v = map(int,line.split())
    unit = integer(1)<<a
    center = q*unit
    u = (root & (unit-1)) + v*unit
    n = c*((integer(1)<<k)+1)
    residual,rem = divmod(n-(2*u**3+u)//3-4*center**3-2*center,4*center)
    assert u>0 and not rem and 0<residual<center**2
    while residual%4==0:
        residual//=4
    assert residual%8!=7 and k not in observed
    observed.add(k)
expected = {k for k in range(120,last+1)
            if k<151 or k%32768==111 or k&(k-1)==0 or k==last}
assert observed==expected
print(f'c={c}: recomputed {len(observed)} complete, uncompressed square-form tests.')
