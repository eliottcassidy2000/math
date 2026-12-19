# Actual primes realize the seven-hole branch and a third unpaid extension

This extends the [two arithmetic futures](./gilbreath-double-zero-wheel-two-arithmetic-futures.md), which proved that the 7- and 11-hole branches were both admissible but did not yet supply actual primes for the shorter branch. [Euler's initial scan](https://github.com/eliottcassidy2000/math/blob/8d76b5a16378f8336790716bf370aa1097021ac1/research/euler-gilbreath-unpaid-wheel-ninety-six-million-replay.md) found only the original long witness through 96 million. The following exact examples include the reflected orientations (which need a separate prime search). Every displayed template is a consecutive prime block.

| Template | First prime | Last prime | Holes after two unpaid steps | Next left/right payments |
|---|---:|---:|---:|---:|
| Short, original orientation | 2,747,368,873 | 2,747,368,919 | 7 | 4, 1 |
| Short, reflected | 1,340,301,871 | 1,340,301,917 | 7 | 2, 2 |
| Long, original orientation | 18,540,463 | 18,540,521 | 11 | 1, 2 |
| Long, reflected | 123,520,909 | 123,520,967 | 11 | 0, 1 |

The reflected long block therefore has another free extension: adjoin the immediate left prime **123,520,883**, keeping height **3** and increasing holes from eleven to **nineteen**. Including the initial two-hole seven-prime block, the *same winner* goes **2 → 6 → 11 → 19** without paying anything. At the nineteen-hole block both possible next steps cost **2**. This is an actual run of three unpaid steps, not a bound on its global maximum or a first-column Gilbreath exception. The two short examples already show that the small residue bank's alternate surviving branch is not just a conditional shape.

## Exact certificate

We found these by CRT sieving modulo 223,092,870 (primes 2 through 23); one cycle has 16,200 allowed starts for either short orientation and 20,160 for either long orientation, before subsequent residue and primality screening. No independence claim is used. For the four examples below, trial division certifies all primes and all skipped interior values, including the neighbors needed for the payments. No first-occurrence claim is needed.

```python
from math import isqrt
A=(0,2,12,14,18,20,24)
catalog=[[2747368873,[0,16,18,28,30,34,36,40,46],7,4,1],[18540463,[0,16,18,28,30,34,36,40,58],11,1,2],[1340301871,[0,6,10,12,16,18,28,30,46],7,2,2],[123520909,[0,18,22,24,28,30,40,42,58],11,0,1]]
def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))
def fold(a):
    row=[(b-c)//2 for c,b in zip(a,a[1:])]
    while len(row)>1:
        row=[abs(b-c) for c,b in zip(row,row[1:])]
    return row[0]
def holes(p,a):
    return sum((p+x)%3!=0 and x not in a for x in range(a[0],a[-1]+1,2))
def check(p,a,h):
    assert [x for x in range(a[0],a[-1]+1,2) if prime(p+x)]==list(a)
    assert fold(a)==3 and holes(p,a)==h
def actual_next(p,a):
    l,r=a[0]-2,a[-1]+2
    while not prime(p+l): l-=2
    while not prime(p+r): r+=2
    return l,r,fold([l,*a[:-1]]),fold([*a[1:],r])
for p,a,h,L,R in catalog:
    check(p,a,h)
    assert actual_next(p,a)[2:]==(L,R)
p,a=123520909,[0,18,22,24,28,30,40,42,58]
inner=tuple(42-x for x in reversed(A))
assert (holes(p,inner),fold(inner))==(2,3)
assert (holes(p,[*inner,58]),fold([*inner,58]))==(6,3)
b=[-26,*a]
check(p,b,19)
assert actual_next(p,b)==(-56,84,2,2)
```

At the level of ideas, the reusable distinction is between [two inverse branches of a fold](https://github.com/eliottcassidy2000/math/blob/455b9d81cc48798bf5b44fc916120d21e93b6f07/research/euler-gilbreath-wheel-fold-s6-marked-return.md), [an alternate six-point action that preserves its input](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md), and the [Collatz first-hit rule retaining a named mark](./collatz-winning-pair-exact-dyadic-rung-fibers.md). Replacing the local fold by a reflection of the entire word does not map prime intervals to prime intervals; it gives a second shape worth separately finding in the prime row.
