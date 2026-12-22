# Triple-root residue gates: sparse positive dyadic aliases at every cubic skew scale

22 December 2026. Following the [completed 16,384 fixed coefficient fence](https://github.com/eliottcassidy2000/math/blob/6e7348876536c32167db4c20695c37b51efd1baf/research/hadamard-fermat-complete-fence-16384-final-unit-locks.md), extend Hardy's 6487 adjacent-cube argument into an unbounded family. This is a theorem about the positive balanced Vieta basin, not about negative basins, unbalanced skew charts, or Fermat primality in general.

Let a=2^r (r≥1), b≥7, s≥1, and
```
P_(a,b)(s)=a²s³+a²s²+bs−1 = 2^e   (e≥0).
f(t)=t³+at²+bt−a, t=as.
```
Call p a cube gate for a if p>3 is prime, p|a²+27, p=1 mod3, and 2 is not a cube in F_p (equivalently 2^((p−1)/3)≠1 mod p). Impose b≡−9 mod p at any one such gate.

## 1. Exact scale classification and integer bound

Modulo p, f(t)=(t+a/3)^3: the coefficients of t and the constant match since a²≡−27 and b≡−9. Also f(as)=a2^e=2^(r+e); it follows that r+e≡0 mod3. In fact a cube gate exists **if and only if r≡0 mod3**. Indeed 2^(2r)≡−27=(-3)^3 and 2 has order three in the quotient F_p^*/(F_p^*)³, forcing 3|r. Conversely p=7 is always a gate for r multiple3, because 2^(2r)=1 mod7 and 2 is a noncube. Prime13 is another gate whenever r≡3 mod6.

Let M=2^((r+e)/3), so f(t)=M³. Since f(t)>t³ for t=as≥a and b≥7, M>t≥a. Both M and a are powers of two, hence M divisible by a. Write M=t+δ with δ≥a a multiple of a. Expanding gives the exact identity
```
b = (3δ−a)t + 3δ² + (δ³+a)/t.
```
Every positive term is retained. In particular b>2a(t+δ)=2aM≥4a². Thus for b≤B the scale a and the exponent of M are both logarithmically bounded. Moreover
```
t | M³+a,
b=(M³+a)/t−t²−at.
```
Consequently the total number of positive dyadic solutions across *all* cube-gated dyadic scales and coefficients b≤B is O_ε(B^ε) for each ε>0. Proof: there are O(log² B) possible scale and power-of-two pairs (a,M); each M³+a≤O(B³) has O_ε(B^(ε/2)) divisors by the elementary divisor bound, absorbing log² B. This is substantially stronger than the general density-one upper bound within these particular residue progressions. It counts triples (a,b,s), not just distinct b, and remains uniform over all available gates.

One may use p=7 for every cubic scale with b≡5 mod7. At a=8, the two gate progressions are b≡5 mod7 or b≡4 mod13, precisely 19/91 of the b≡1 mod3 progression. The exceptional 6487 belonged to both cubic-residue mechanisms; this proof forces e multiple3 without a large scalar wheel. The 6487 adjacent cube bound is also sharpened by M>t and the multiple-of-a step.

## 2. Exact positive-basin certificate through 2^40, across every cube-gated scale

The inequality b>4a² means only r=3,6,9,12,15,18 can have a positive alias for B=2^40. Write e=3j, M=2^(r/3+j). Since s|2^(3j)+1 and (s+1)2^(2r/3)≤2^j, enumerate the divisors of 2^(3j)+1 for
```
2r/3+1 ≤ j ≤ 39−4r/3.
```
Recover b=(2^(3j)+1)/s−a²s(s+1), then test the coefficient bound, b≡1 mod3, and membership in at least one gate progression.

|r|All cube gates p|Actual positive dyadic triples|
|---:|---|---:|
|3|7,13|13|
|6|7,19|7|
|9|7,13,67|6|
|12|7,37,211|0|
|15|7,13,19,79,1123|2|
|18|7,613,3907,4099|0|

All 28 actual triples are checked by exact gcd against the corresponding F_n with n=e+r+1, T=a2^e, and D_b^a(T)=T^4+aT³+bT²−aT+1. All gcds are 1. Thus **no positive balanced Vieta basin in any of these gate progressions b≤2^40 supplies a common prime factor at its proper-candidate rung**. At a=8 alone the covered coefficient set contains 76,522,787,280 integers b≡1 mod3 between 7 and 2^40, but just thirteen positive dyadic aliases. The finite negative-basin question is not included in that immense count.

[Exact factor and recursive Pratt certificate](https://github.com/eliottcassidy2000/math/blob/86819f5c6ea1929d81a6e3ae644a3f732035b548/research/gauss-fermat-cubic-gate-divisor-certificate.json) and [independent standard-Python arithmetic replay](https://github.com/eliottcassidy2000/math/blob/8298a1a45c1dbb04dc3e48246b5f7fc1e279f6b6/research/gauss-fermat-cubic-gate-divisor-replay.py). The replay verifies 147 distinct primes by exact recursive order witnesses, checks all factorizations, enumerates the complete divisor bank, and performs all 28 modular gcds. It does not rely on any probabilistic primality or factoring status. For the covered coefficient count at a=8, the individual mod7/mod13 counts are 52,357,696,560 and 28,192,605,840 with overlap 4,027,515,120.

## Historical transfer

[Pratt certificate through the frieze and signed modular wedge](https://github.com/eliottcassidy2000/math/commit/a2776e9364273d2743ab1256303aaa7ac1615756) gives the actual recursive order lock needed for the divisor bank. [March cubic-residue coset tournaments at p13](https://github.com/eliottcassidy2000/math/commit/ff706731f0c6c303552473b227acca648e5757df) retains the quotient by cubes rather than only cardinality. [Petersen edge/Fermat and digit-cube charts](https://github.com/eliottcassidy2000/math/commit/9172dd8711e53d0d88ddc382a53bcc7f627a2200) distinguished a geometric coefficient transformation from a numerical echo. Here the scale selection r≡0 mod3 is a genuine multiplicative quotient law, and adjacent permitted cubes are separated by the physical dyadic lattice spacing a.

The next meaningful task is a comparable subpower alias count for negative basins; the quadratic terminal geometry there has separate constraints and no cube-gate implication has been asserted.
