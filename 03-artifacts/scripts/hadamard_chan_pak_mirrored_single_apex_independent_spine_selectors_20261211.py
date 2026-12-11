"""Check the three-switch seam by a literal Hamilton-path split at the apex."""
from itertools import product

cores = ('100101','010110','101001','011010')
def blocks(x, y):
    l = format(x,'b').translate(str.maketrans('01','10')) if x else ''
    r = format(y,'b')[::-1] if y else ''
    return l,r

def split_paths(w):
    n=len(w)
    full=(1<<n)-1
    value=0
    for s in range(1<<n):
        left= not s or w[s.bit_length()-1]=='1'
        right=full^s
        value+=left and (not right or w[(right&-right).bit_length()-1]=='0')
    return value

def inv(w):
    return sum((1<<(j-i-1))+(j==i+1)
               for i,a in enumerate(w) if a=='0'
               for j,b in enumerate(w) if j>i and b=='1')

def expected(x,y):
    l,r=blocks(x,y)
    H=19+83*x+53*y+256*x*y+inv(l)+inv(r)+(x&1)+(y&1)
    D=30*(y-x)
    E=4+8*(x+y)
    return H,H+D,H-E,H+D-E

for x,y in product(range(8),repeat=2):
    l,r=blocks(x,y)
    assert tuple(split_paths(l+'1'+w+'0'+r) for w in cores)==expected(x,y)
for x,y in product(range(64),repeat=2):
    l,r=blocks(x,y)
    assert tuple(1+inv(l+'1'+w+'0'+r) for w in cores)==expected(x,y)
assert expected(1,2)==(723,753,695,725)
print('256 literal path checks and 16,384 inversion checks')
