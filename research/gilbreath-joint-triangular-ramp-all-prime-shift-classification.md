# Which shifted triangular ramps fit on one wheel?

[Shannon's 24-unit separation](https://github.com/eliottcassidy2000/math/blob/b8b539c576bca7f39d38ee44676fc87d7772d331/research/shannon-gilbreath-elliptic-trace-joint-ramp-phase.md) is the smallest positive even separation for the robust three-nonsquare test on every odd prime. There is an exact test for **every** separation, and arbitrarily many distinct single ramps can share the two-ramp start.

## One shift: a finite table plus one integer obstruction

For a positive even shift s put c=4s. A common robust phase at p means
```
χ_p(X)=χ_p(10−X)=χ_p(X+c)=−1.
```
All odd primes admit such a phase **if and only if** (i) no prime divisor of c+10 is 3 mod 4, and (ii) the following finite tests pass:
```
 p   allowed c mod p (a complement means all other residues)
 3   {0}
 5   {0,1,4}
 7   {0,1,5}
11   complement of {1,3,7}
13   complement of {8}
17   complement of {10,12,14}
19   complement of {9}
23   complement of {13}
```
At a prime dividing c+10, the two forms X+c and 10−X are opposites, so both cannot be nonsquares when χ_p(−1)=−1. This is a collision of *opposite signed* tests, not an aggregate character cancellation. Conversely, at p≥29 a collision at p|c removes a repeated test, and a collision at p|c+10 with χ_p(−1)=1 does the same. The remaining two distinct forms have at least (p−5)/4 common nonsquare values: expand their two indicator factors, use the quadratic sum of two distinct linear roots, and subtract at most four for the two roots. At good primes the Frobenius calculation from the 24-unit example carries over with 96 replaced by c. The two linear pair terms stay the same, the three roots contribute at most 12 in total, and [Hasse's bound](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf) again gives 8N≥p−15−2√p>0 for p≥29. The small-prime table is obtained by direct enumeration:
```js
for(const p of [3,5,7,11,13,17,19,23]){
  const V=Array.from({length:p},(_,i)=>i), S=new Set(V.map(i=>i*i%p));
  const m=x=>(x%p+p)%p;
  console.log(p,V.filter(c=>V.some(x=>[x,10-x,x+c].every(y=>!S.has(m(y))))));
}
```
The 3-test and even shift require s to be a multiple of six. At s=6 the test mod 7 fails, and at s=12,18 the test mod 5 fails. The known s=24 passes, and s=30 passes too (c+10=130). Thus the minimum is structural; it is not an artifact of picking one good curve.

## Any finite number of simultaneous starts

For k distinct single-ramp shifts want the tests X, 10−X, X+c₁,…,X+c_k all nonsquare at the same X. Put m=k+2, choose a bound B≥53 with √B>m·2^m, and let L be twice the product of all odd primes up to B. Choose distinct nonnegative integers t_i, and set
```
c_i = 96 + 106 (L t_i)^2,     s_i=c_i/4.
```
Each s_i is an even integer. At every p≤B the extra forms all reduce to X+96, so the original 24-unit test supplies a common phase. At a larger prime, repeated forms with the same sign may be removed. The only opposite-sign collision can occur when p divides c_i+10 or 10. But c_i+10=106(1+(L t_i)^2), and every odd divisor of 1+a² is 1 mod 4 (a gives a unit of order 4). The only odd prime of 106 is 53, also 1 mod 4. Hence every such collapse is compatible and may also be removed.

Let r≤m be the remaining number of distinct roots. In the expansion of ∏(1−χ(form)), any nonempty subproduct has simple distinct roots. [The multiplicative Weil bound, as stated in Alon–Goldreich–Håstad–Peralta's quadratic-character construction](https://web.math.princeton.edu/~nalon/PDFS/aghp4.pdf#page=9), bounds its sum by (j−1)√p at subset size j. At each excluded root the product is at most 2^(r−1). Thus the exact count of common phases satisfies
```
2^r N ≥ p − r·2^(r−1)√p − r·2^(r−1) > 0   for p>B.
```
This argument prices the whole joint extension rather than pairwise compatibility. For three distinct forms the highest subproduct is elliptic; more shifts put higher-genus quadratic covers in the same expansion. For the actual finite ramp union, choose its common cap divisible by the odd wheel primes up to the total number of positions and large enough to make all gaps positive. CRT then selects one marked residue. Primes beyond the number of positions cannot be exhausted, and the shifts are even. This proves tuple admissibility jointly for any finite number of starts, not adjacency or a rational-rank test.

Archive transfers: the [Paley trace and rank distinction](https://github.com/eliottcassidy2000/math/blob/aa5eebc22549793039b1d5b3fae94607897665f5/research/shannon-paley-elliptic-full-card-rank-blindness.md) identifies the correct arithmetic statistic; the [compatible square-class signs](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) explain why repeated roots can be removed only after inspecting sign; the [marked-gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the very same X across each local comparison.
