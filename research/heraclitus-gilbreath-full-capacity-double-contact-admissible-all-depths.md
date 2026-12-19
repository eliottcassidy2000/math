# Full-capacity double contact at every depth: an admissible minimal-cap template

[Hardy's finite prime census](https://github.com/eliottcassidy2000/math/blob/5f0f5a2102188d9349ebcd1260382701fb32e09e/research/hardy-gilbreath-prime-right-edge-repeated-zero-optimal-banks.md) finds actual prime windows carrying the unit continuation, but no full-capacity depth six through its tested range. This note gives an unconditional all-depth local template, and a conditional prime realization under Dickson. It concerns normalized prime half-gaps and the absolute-difference right edge, not the leading-one conjecture.

For every first-hit depth t≥3, take the top half-gap row
```
x,y,1,2,4,...,2^(t−1)
```
where (x,y) is (2,3), (6,2), (5,3), (1,2) at t mod 4 equal to 0,1,2,3 respectively. Its right edge is exactly
```
2^(t−1),...,4,2,1,1,1.
```
This is the full-capacity first bank with two unit drivers appended, so every launch through 2^t−1 hits zero at least twice. The maximum half-gap is exactly 2^(t−1), the least possible since that is already the first driver.

**Fold proof.** The geometric suffix has right edge descending powers of two and every leftmost value equal to 1. Prepend y, then x. The new leftmost columns obey b_0=y, b_(j+1)=|b_j−1| and c_0=x, c_(j+1)=|c_j−b_j|. The two new right-edge heights are b_t and c_(t+1). Direct substitution at t=3,4,5,6 gives both equal to 1 with the listed choices. From b_t=1 onward b alternates 1 and 0. Starting from c_(t+1)=1, those two drivers toggle c once in two steps and therefore restore it after four. This proves the four progressions. Locality preserves the original edge entries.

**Every prime modulus leaves room.** Measure offsets in half-gap units. The geometric part has offsets x+y+2^j−1 for 0≤j≤t, and the only additional offsets are 0 and x. For any odd prime p not dividing (x+y−1)(y−1), the residue x+y−1 is missing. Both factors consist only of powers of 2 and possibly 7 (or equal 1). At 7 the powers of 2 have period 3, so those offsets and the two extras occupy at most five residues. Multiplying offsets by 2 keeps these omissions at odd primes and makes the entire set even at 2.

For each fixed t, one can also force every non-target integer between the endpoints to be composite: give it its own prime larger than the entire span, and fix the start modulo those primes by CRT. No target is forced divisible by one of these primes. In that progression the target affine linear forms remain admissible: a prime not dividing the progression modulus sees a translated and invertibly rescaled copy of the original offset residues; a prime dividing the modulus divides none of the forms. Thus Dickson would supply infinitely many **consecutive-prime** windows of these exact half-gaps at each t, without increasing the cap. The CRT construction alone does not prove that the targets are prime.

Exact replay verified 126 depths (3 through 128) and 2,365 nontrivial modulus tests; the proof covers all depths and primes.
