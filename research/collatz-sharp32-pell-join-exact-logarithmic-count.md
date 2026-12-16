# The sharp square-join pair has an exact logarithmic census

The [sharp horizon](https://github.com/eliottcassidy2000/math/blob/5593eaf8d5f76246eb78f2c93e02a8ba526f970a/research/collatz-shared-square-joins-sharp-31-32-pell-witness.md) is 32: no pair through 31, and two genuine 32-step joins on the same seed on every rung k≥7. Fix the two tapes in that proof, and count distinct starting integers n≤X on a fixed rung. The count is
```
     N_k(X) = 4 log X / (T_k log(5+2√6)) + O(1),
     T_k = 7377660249 · 2^(3k−2).
```
The error is uniformly bounded in k≥7. This counts both positive Pell branches, with no doubling from signed square roots. In particular the number of positive seeds through X satisfying these particular two tapes and belonging to *any* of the permitted rungs is
```
     (32 / (7 T_7 log(5+2√6))) log X + O(log log X),
     T_7 = 3868018736627712.
```
It is a census of one fixed tape pair, not all length-32 pairs and not Collatz descent.

## Signed Pell clock and strict first meetings

Use P=14755320499, J=3486784401, K=92064214136 and U=5+2√6. For the fixed tapes the first raw sum is 4v² (an integral first square must be even) and the second is u²=6v²−5. The two sums are affine in B, and the resulting exact relation is B=(8Jv²+K)/P and n=B−5. The linked affine replay guarantees actual fresh first meetings and smaller rivals on the legal ray for all sufficiently large B, with one absolute lower bound independent of k.

All solutions with v>0 can be written uniquely with signed u as u+v√6=(1+√6)U^e for e∈Z, after selecting one u sign for each v. Indeed, reducing any positive norm −5 element under powers of U into [√5,U√5) gives v≤4 and u≥0. Direct substitution leaves just 1+√6 and 7+3√6. The second equals (−1+√6)U, so flipping the sign of u interchanges the two reduced-interval representatives, up to a power of U: it sends the element to its negative conjugate. They are distinct normalized representatives in a half-open fundamental interval. Thus a given v is counted exactly once by using all signed e in the first orbit. The finitely many small values removed by the first-meeting checks contribute at most an absolute constant.

P is prime by trial division. The norm-one unit has order P−1=2·3·1523·1614721 modulo P (verify by repeated squaring after dividing by each distinct prime factor). The requirement v²≡7090758744 mod P has four nonzero sign states (u,v), arising from two signs for each coordinate. They occur at the exponents
```
4920977179, 5666050279, 12298637428, 13043710528    mod P−1.
```
The first two are odd, the other two even. Writing U^(2^a)=A_a+D_a√6 gives valuation v₂(D_a)=a+1 and v₂(A_a−1)≥a+2. Thus at either fixed exponent parity, adding 2^a changes v at bit a+1. At precision 2^(3k), v visits exactly the residues 1 mod 4 in the even parity class and 3 mod 4 in the odd parity class. The target v² at this precision is 1 mod 8. Its four roots are ±r and ±r+2^(3k−1). Within each parity class of e the two appropriate roots differ by 2^(3k−1), and correspond to e values differing by 2^(3k−2). Hence there is a single allowed dyadic class for each parity modulo 2^(3k−2). CRT with the four odd-prime phases gives exactly four classes modulo T_k=(P−1)·2^(3k−3). The required ternary cylinder is automatic from the displayed B formula, as in the archived all-rung proof.

## Count actual seeds, not available residue cells

For Z=(1+√6)U^e, v=(Z+5/Z)/(2√6). It follows that log(n)=2|e| log U+O(1) as |e| grows. Thus n≤X cuts out one integer interval of length log X/log U+O(1). Counting four residue classes in the interval has an absolute O(1) error independent of their common period, proving the fixed-rung assertion.

To sum uniformly, count the high-rung tail together: if k≥K then B≡0 mod 2^(3K). The resulting condition v²≡−K₀/(8J) mod 2^(3K−3), where K₀=92064214136, is 1 mod 8 once K≥2. The same dyadic lift counts at most two dyadic classes modulo 2^(3K−5), one per parity; include the odd-prime condition if desired. The number of such e with n≤X is O(1+log X/2^(3K)). Choose K of order log log X so 2^(3K)≥log X. This gives O(1) for the combined tail, and summing the O(1) errors for k<K costs O(log log X). The main terms sum with ratio 1/8. This packages the two perspectives: an arbitrarily fine steerable address on each rung, but only logarithmically many actual integers in a height window.
