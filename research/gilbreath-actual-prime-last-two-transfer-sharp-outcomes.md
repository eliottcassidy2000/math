# Actual prime append aliases: the last two drivers can give either 0 versus 2 or 0 versus 4

[Hadamard's genuine prime aliases](https://github.com/eliottcassidy2000/math/blob/9eb047407ad4a5ceca3af96c60ad285118973fd0/research/hadamard-gilbreath-actual-prime-one-transfer-matched-apertures.md) preserve a raw gap histogram, the aperture, a parity tape and named residue reports. In the subfamily obtained by swapping just the first two raw gaps and keeping the later gaps and the append gap fixed, only the last two driver entries can change: earlier driver entries depend only on a common raw suffix.

## Exact two-driver equation

Fix the common incoming value z into the last two folds. The two drivers are (a,b) and (a+2,b-2), with a>=0,b>=2. Their zeros are z=a+b and z=a-b if the latter is nonnegative, or z=a+b and z=a-b+4 if that is nonnegative. The upper zero is common. At the exclusive lower zero z=a-b of the first driver the second fold returns 4. At the exclusive lower zero z=a-b+4 of the second, the first fold returns ||4-b|-b|, which is 4 for b>=4, and 2 for b=3. When b=2 the alleged lower zero of the second is the common upper zero, so it is not exclusive. Consequently **the only possible zero/nonzero aliases are 0 versus 2 or 0 versus 4** in half-gap units. The two appear on actual adjacent primes, not merely in a synthetic driver edit.

## Certified windows

At four pre-append gaps the genuine windows are
```
 786173, 786179, 786197, 786211, 786223 |  786241
4678703,4678721,4678727,4678741,4678753 | 4678771
```
Their half-gap tapes including the append are (3,9,7,6,9) and (9,3,7,6,9). Right drivers are (6,1,1,3) and (6,1,3,1). The common incoming value after the first two folds is 2. The terminal pair gives 2 and 0, realizing the exceptional b=3 case. The one-based ranks are 62929 and 327553, congruent modulo 16; initial primes match mod 30 and corresponding positions match mod 6.

At five pre-append gaps another pair is
```
 517043, 517061, 517067, 517073, 517079, 517081 |  517087
6196703,6196709,6196727,6196733,6196739,6196741 | 6196747
```
The driver vectors (1,2,2,2,4) and (1,2,2,4,2) give 4 and 0. Here the one-based ranks 42826 and 425418 agree even modulo 128. Their starts agree mod 30 and every position agrees mod 6. In both examples the last raw gap and its finite common right suffix are preserved, the driver parity is fixed, and the aperture sum is fixed.

An exact sieve through 16,000,000 found witnesses at all pre-append depths 3,4,5,6 for this specific swap/phase pattern, with the earlier depth-three and depth-six windows appearing among them. This is a finite readout obstruction. The full Gilbreath leading column still begins at 2, while none of these windows does. It gives no counterexample to that conjecture.

## Minimal replay of the positive claims

```python
from bisect import bisect_left
from math import isqrt
pairs = [
 ([786173,786179,786197,786211,786223,786241],
  [4678703,4678721,4678727,4678741,4678753,4678771],16,[0,2]),
 ([517043,517061,517067,517073,517079,517081,517087],
  [6196703,6196709,6196727,6196733,6196739,6196741,6196747],128,[0,4]),
]
N=max(w[-1] for row in pairs for w in row[:2])
b=bytearray(b'\1')*(N+1); b[:2]=b'\0\0'
for d in range(2,isqrt(N)+1):
    if b[d]: b[d*d::d]=bytes(1+(N-d*d)//d)
P=[i for i in range(N+1) if b[i]]
def receipt(W):
    i=bisect_left(P,W[0])
    assert P[i:i+len(W)] == W
    g=[(y-x)//2 for x,y in zip(W,W[1:])]
    a=g[:-1]; d=[]
    while a:
        d.append(a[-1])
        a=[abs(x-y) for x,y in zip(a,a[1:])]
    z=g[-1]
    for v in d: z=abs(z-v)
    return i+1,g,d,z
for W,V,R,outcomes in pairs:
    i,g,d,z=receipt(W); j,f,e,y=receipt(V)
    assert (i-j)%R==0 and (W[0]-V[0])%30==0
    assert all((u-v)%6==0 for u,v in zip(W,V))
    assert g[:2] == f[:2][::-1] and g[2:] == f[2:]
    assert d[:-2] == e[:-2] and sorted(x-y for x,y in zip(d[-2:],e[-2:]))==[-2,2]
    assert sorted([z,y])==outcomes
```
