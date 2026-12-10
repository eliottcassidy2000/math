# LRC(14): the three-shell prime clocks need only a short transfer

**Status: PROVED** for prime-denominator tests at 43, 47 and 53; counts and speed bank **FINITE-EXACT**. This extends the [two-shell decoder](riemann_lrc14_two_shell_prime_doubling_cycles_20261210.md), not a claim about real-time LRC.

For p in {43,47,53}, suppose no speed is zero mod p and again quotient nonzero residues by opposite signs. An inverse-speed label x now forbids x, 2x, 3x. The projected multiplicative group is cyclic. Write it in exponent coordinates for a generator g. At time index j the three possible starts are j, j-log_g(2), j-log_g(3), so the time is good exactly when those three start labels are all omitted. Reversing the exponent coordinates and translating the shape reduces the list to the following offsets:

| p | Cycle length h | Generator g | Logs of 2 and 3 | Short shape | Minimum blocking size | Blocking sets of size 13 |
|---:|---:|---:|:---:|:---:|---:|---:|
| 43 | 21 | 15 | 18, 17 | 0,1,4 | 9 | 68649 |
| 47 | 23 | 2 | 1, 19 | 0,4,5 | 9 | 141381 |
| 53 | 26 | 3 | 23, 1 | 0,3,4 | 11 | 125140 |

The shape has span at most five despite the long natural jump at p=53. A binary cyclic word records omitted starts. With shape (0,u,w), retain the latest w bits. For each appended bit multiply the transition weight by x if it is an omission and by y if positions 0,u,w in the resulting window are all omissions. The trace of the h-th power of this 2^w-state transfer gives every joint count: the coefficient of x^i y^j counts labelled words with i omissions and j good projective times. The trace closes the cyclic seam; each periodic word yields exactly one starting memory at a fixed labelled origin. Set y=0 for blocking, as in this exact replay:

```python
from collections import defaultdict
def blocking(h,u,w):
    out = [0]*(h+1)
    probe = 1 | (1<<u) | (1<<w)
    for seed in range(1<<w):
        dp = {(seed,0):1}
        for _ in range(h):
            new = defaultdict(int)
            for (s,k),cnt in dp.items():
                for b in (0,1):
                    ext = s | (b<<w)
                    if ext & probe != probe:
                        new[ext>>1,k+b] += cnt
            dp = new
        for k in range(h+1):
            out[k] += dp.get((seed,k),0)
    return h-max(k for k,n in enumerate(out) if n), out[h-13]
assert [blocking(*r) for r in [(21,1,4),(23,4,5),(26,3,4)]] == [
    (9,68649),(9,141381),(11,125140)]
```

### What the two-shell marginal loses

Take p=43, g=15, and label the occupied starts by exponents. The sets {0,...,9,13,14,15} and {0,...,9,14,15,16} each have counts (5,4,4) on the three doubling cycles (residues of the exponent mod 3). They each have exactly two good projective times under the artificial two-shell test, but under the actual three-shell test they have one and zero, respectively. The missing information is the alignment of the two-shell survivors with the third omitted start on the **same** clock. Separate marginal counts cannot reconstruct this coupling.

### Primitive simultaneous control through 53

The CRT construction in the preceding note works for all ten primes from 17 through 53, using blocking sets of size 13 in each new prime. The following set includes 1 and has no speed divisible by any of the ten primes, yet every numerator at their prime denominators fails:

```python
V = [1, 146819783950369, 453957484451733, 477227485701493, 511643612025564, 513053207182078, 515245083018453, 592858048783815, 762797221740135, 859939012381092, 881855334541735, 913802473549139, 943579899307172]
P = [17,19,23,29,31,37,41,43,47,53]
assert len(set(V)) == 13 and min(V) == 1
for p in P:
    assert all(v % p for v in V)
    assert all(any(14*min((a*v)%p,(-a*v)%p) < p for v in V)
               for a in range(1,p))
```

The next prime, 59, has four shells and needs a different short-shape calculation. This example places no restriction on composite denominators or continuous witnesses.

### Why no finite bank of large primes can suffice, even at maximal loneliness

The bare fact that a prime bank can miss is already visible in the tight set V_0={1,...,13}. If all its distances at t are at least 1/14, the fourteen points 0,t,...,13t have pairwise circular distances at least 1/14. Their successive gaps therefore all equal 1/14, so t has reduced denominator 14. In particular no prime denominator is good.

The obstruction also holds with a **strict** real-time witness, without using any zero speed residues. For *any* finite bank B of primes larger than 13, let P be their product and take the thirteen speeds v_i=1+i(P+1), i=0,...,12. These are distinct and primitive, and modulo each p in B they agree with 1,...,13, all nonzero. Thus none of the bank's tests can succeed. But every v_i is odd, so all distances at t=1/2 are exactly 1/2, the maximum possible. The argument also works for any finite denominator bank coprime to 2 whose denominators are not divisible by 14, dropping the nonzero-residue condition where necessary.

The explicit CRT vector printed above realizes independently chosen blocking patterns; it too has a strict witness (at 1/8 its minimum distance is 1/8). The actual new role of the short-shape transfer is to **classify and count** all blocking projective class-sets at these primes, not to establish for the first time that a finite prime bank can miss.
