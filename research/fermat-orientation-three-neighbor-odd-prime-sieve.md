# An odd-prime sieve for the Fermat orientation offset

For n≥2 let M=2^(2^(n−1)). Write any noncanonical primitive orientation as a=M−h, a>b>0, with a²+b²=M²+1. Thus b²=2Mh−h²+1. This supplements the [archived height fence](https://github.com/eliottcassidy2000/math/blob/f63143534f1d700c3cc5229a6ea4469cce2d4aea/research/fermat-rational-ray-height-fence.md): it constrains prime factors of h−1 and h+1 simultaneously, regardless of n.

## Exact odd-prime-power restrictions at the three neighboring integers

Put S=2^(2^(n−2)), so M=S². For every odd prime power l^k:

- If l^k divides h−1, then (b/S)² ≡ 2 (mod l^k).
- If l^k divides h+1, then (b/S)² ≡ −2 (mod l^k).
- If k=v_l(h)>0, exactly one of b−1 and b+1 has valuation k and the other has valuation zero. Indeed (b−1)(b+1)=h(2M−h), in which the second factor is prime to l. Dividing at the appropriate sign gives the exact unit mark
  (b−ε)/h ≡ ε M (mod l^k),
  with the quotient interpreted locally, ε∈{1,−1}. This follows by dividing the product by h and inverting b+ε modulo l^k.

Consequently the odd primes in h−1 can only be 1 or 7 modulo 8, and those in h+1 can only be 1 or 3. This is stricter than requiring the character of each whole neighbor to have the right sign; two locally forbidden factors cannot cancel. At each permitted odd prime the displayed square-root condition has exactly two solutions modulo every power, by simple-root lifting. The root sign is a genuine named mark.

## Density bound uniform in the Fermat rung

In [Selberg upper-bound sieve](https://ford126.web.illinois.edu/sieve2023.pdf) terms, the forbidden offset residues modulo l are:
- none for l≡1 (mod 8);
- 1 for l≡3;
- −1 for l≡7;
- both ±1 for l≡5.

These form a sieve of dimension one: by the prime harmonic sums in the four fixed progressions the local density product up to z is comparable to 1/log z (the coefficient is (0+1+1+2)/4). For squarefree d supported on odd primes there are ν(d)=∏ν(l) marked classes and the exact interval count is Hν(d)/d+O(ν(d)), by CRT. Applying the standard Selberg upper bound with a small fixed power of H as cutoff gives O(H/log H) permitted offsets in [1,H]. The same bound holds on any translated interval of length H since the CRT error is unchanged. This is a bound on admissible offsets, not on how often a new orientation occurs.

The logarithmic dimension is precisely the addition of the two half-dimensional prime screens. It comes from the two quadratic fields rather than from a fixed list of Fermat divisors. A fixed wheel cannot give a contradiction: for any finite bank of primes, h≡0 at every bank prime avoids the two forbidden neighbor residues, and the h-lane has the simple roots ±1 locally. The height fence and the wheel therefore constrain different aspects of the same address.
