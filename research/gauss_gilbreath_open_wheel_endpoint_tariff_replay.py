#!/usr/bin/env python3
from math import gcd
W, S = 255255, 244974
N, B, CAP = 345744867380, 677254, 259308653508
def mark(z):
    return 1 if (-z*pow(2,-1,W)-5141)%W >= (W-1)//2 else -1
assert [z for z in range(W) if mark(z)==mark(z+1)] == [S]
assert gcd(S,W)>1 and gcd(S+1,W)>1
assert all(gcd(S+d,W)==1 for d in (-1,2,22,23))
assert [mark(S+d) for d in (-1,2,22,23)]==[-1,-1,-1,1]
def minimum(b):
    return (N-1+(b-2)*W+3)//2
q=minimum(B)
assert q==259308413321 and q<=CAP<minimum(B+2)==259308668576
assert 2*CAP-(N-1)<B*W
# Compressed construction: first wrap uses +23,+1,+(W−24).
# Extra bounces at the middle pair contribute equal positive and negative marks.
bounce=(N-B)//2
segments=[(23,1),(1,1),(W-24,1),(W,B-3),(3,1)]
assert all(d>0 and d%2==1 for d,_ in segments)
assert sum(d*k for d,k in segments)==(B-2)*W+3
assert sum(k for _,k in segments)+2*(bounce-1)==N-1
assert bounce==172872095063
print("Minimum K",bounce,"minimum Q",q,"cap headroom",CAP-q)
