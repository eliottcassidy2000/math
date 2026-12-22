# Full actual three-switch prime cube modulo 30030

**FINITE-EXACT, unconditional.** Completes the [four-mask phase table](https://github.com/eliottcassidy2000/math/blob/f3e47ad536d27e457473f545139ced7663b0f8a0/research/euclid-gilbreath-actual-prime-collisions-mod30030.md) and extends the [mod-2310 cube](https://github.com/eliottcassidy2000/math/blob/44a61d9e94da597e25228fb4c93b162b650d1157/research/littlewood-gilbreath-actual-prime-three-switch-cube-common-mod2310.md). All eight switch masks now occur in actual consecutive-prime windows of span 102, all starting at 11309 mod 30030.

| Mask | Starting prime | Apex |
|---:|---:|---:|
| 0 | 384948455189 | 0 |
| 1 | 64339406429 | 6 |
| 2 | 55618694429 | 6 |
| 3 | 264471398489 | 0 |
| 4 | 6876370799 | 6 |
| 5 | 103058106449 | 0 |
| 6 | 1421961839 | 0 |
| 7 | 189607389269 | 6 |

Masks 1,2,4,6 came from the previous table. Searching the same phase above 100 billion with a fixed-endpoint presieve through 4000 and integer modular primality tests found masks 0,3,5,7 before 385 billion. The independent exact certificate below uses trial division of *all* points, not just the desired prime positions.

Splitting these eight actual windows by parity of the three switches gives equal distributions of every one- and two-gap marginal, the starting wheel phase, and all named pair boundaries. The apex is identically zero in one bank and six in the other. This is an unconditional bulk prime-gap obstruction, not a leading-wall counterexample or proof of Gilbreath.

```python
from math import isqrt
starts=[384948455189,64339406429,55618694429,264471398489,6876370799,103058106449,1421961839,189607389269]
def prime(n):
    if n%2==0: return n==2
    return n>1 and all(n%d for d in range(3,isqrt(n)+1,2))
for w,n in enumerate(starts):
    assert n%30030==11309
    want=[0]
    for j in range(3):
        want.extend([30*j+(18 if (w>>j)&1 else 12),30*(j+1)])
    want.append(102)
    got=[i for i in range(103) if prime(n+i)]
    assert got==want
    g=[b-a for a,b in zip(got,got[1:])]
    while len(g)>1: g=[abs(b-a) for a,b in zip(g,g[1:])]
    assert g[0]==6*(w.bit_count()%2)
```
Trial division of all 824 positions was run. This certifies witnesses, not global minimality of their starting primes.
