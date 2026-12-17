# A 42-prime CRT guard bank for the cap-144 twelve-site word

**Later update.** The unrestricted minimum is now [exactly 40](https://github.com/eliottcassidy2000/math/blob/c14c407cae6f6e6dcff74d50154a2f8b83e47631/research/gilbreath-cap144-exact-40-crt-guards.md), combining a [39-guard exclusion](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md) with an explicit bank. The separate 42-guard construction below remains a certificate with all paid primes at most 283.

The additional CRT preblocking cost in the original check lies in **[39,42]**, improving the [39–44 bracket](https://github.com/eliottcassidy2000/abstract-structures/blob/88455abfea5943f4586a158eec1ee35b16965613/research/gilbreath-cap144-twelve-site-crt-guard-cost-39-44.md). The lower end is that existing exact result; the new claim is the explicit 42-prime upper bound, not that 42 is optimal. It uses **no singleton guards** and its largest guard prime is 283.

The [cap-144 twelve-site chart](https://github.com/eliottcassidy2000/math/blob/7af64fbd9bf428986b114003e618931b2ef7fbb2/research/gilbreath-induced-twelve-cycle-sharp-gap-cap-144.md) has 145 unmarked half-sites after the forced holes 1 mod 3, 4 mod 5, and 2 mod 7. The new guards hit 136 of them once, eight twice, and one three times. Each additional prime is assigned just one residue, all of which avoid the twelve marked sites. CRT imposes `start ≡ −2r (mod p)` for a selected pair (p,r). For sufficiently large odd starts these conditions make all other odd numbers in the window composite while not killing any marked site. The progression remains admissible by the original chart's missing residues at the other primes. This is not an unconditional occurrence of twelve consecutive primes.

The cover was found by integer programming and checked without a solver using the direct remainder tests below. No bound from the numerical solver is used.

```python
from math import isqrt
from collections import Counter
H = {0,12,18,36,90,162,227,257,305,323,335,341}
F = [(3,1),(5,4),(7,2)]
A = [[11,10],[13,8],[17,11],[19,9],[23,15],[29,26],[31,19],[37,3],[41,1],[43,20],[47,11],[53,48],[59,33],[61,60],[67,50],[71,31],[73,53],[79,71],[83,57],[89,6],[97,19],[101,100],[103,80],[107,78],[109,13],[113,108],[127,68],[131,27],[137,111],[139,137],[149,141],[151,17],[157,155],[163,4],[179,132],[181,146],[211,110],[223,5],[229,41],[241,56],[251,75],[283,35]]
U = [x for x in range(342) if x not in H and all(x%p!=r for p,r in F)]
prime = lambda p: p>1 and all(p%d for d in range(2,isqrt(p)+1))
assert len(U)==145 and len(A)==len({p for p,r in A})==42
assert max(p for p,r in A)==283 and all(prime(p) and p>7 for p,r in A)
assert all(0<=r<p and all(x%p!=r for x in H) for p,r in A)
assert all(sum(x%p==r for x in U)>=2 for p,r in A)
assert Counter(sum(x%p==r for p,r in A) for x in U)=={1:136,2:8,3:1}
```
