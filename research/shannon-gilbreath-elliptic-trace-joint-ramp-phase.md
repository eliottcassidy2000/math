# One marked start for two ramp mechanisms: an elliptic trace counts the phases

Combine [the two-signed ramp](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) with [Lagrange's single-seam block](https://github.com/eliottcassidy2000/math/blob/0efe1370c095259a69cad966dd1493d540bbc1f0/research/lagrange-gilbreath-primorial-nested-dyadic-ramps.md). Put the single-seam prime center **24 full units to the left** of the two-ramp marked prime. The two wheels then admit a common marked residue at **every odd prime** if H is divisible by the wheel primes. The exact robust local count is a Frobenius trace of the fixed curve
```
E: Y²=X(10−X)(X+96).
```
This gives a concrete Paley/elliptic bridge for a joint prime-template wheel, not a rank test, not a consecutive-prime claim, and not a cryptographic construction.

## Three named neighborhoods

Let y be the full-coordinate marked prime in the two-ramp template. At a prime dividing H its two-ramp conditions are χ(1−4y)=χ(4y+9)=−1. The single-seam center y−24 has test χ(1−4(y−24))=−1, the same as Lagrange's half-coordinate test after converting units. Writing X=1−4y gives the three conditions
```
χ(X)=χ(10−X)=χ(X+96)=−1.
```
These remain sufficient even if some arms do not yet fill their quadratic image. At p≡3 mod4 orient a→b when χ(b−a)=1. Then the allowed fourth vertex satisfies X→0, X→−96 and 10→X. The signs distinguish the two kinds of ramp; replacing them by an unmarked count loses the joint test.

## Trace and exact existence

For an odd p not dividing 3·5·53 the roots 0,10,−96 are distinct. Let a_p=p+1−#E(F_p). If N_p is the common phase count, expansion of the three (1−χ)/2 factors gives
```
8 N_p = p−1−2χ(−1) + a_p − R_p,
R_p = (1−χ(10))(1−χ(96))
    + (1−χ(10))(1−χ(106))
    + (1−χ(−96))(1−χ(106)).
```
The single sums vanish. For each quadratic pair the character sum is minus its leading coefficient's character, by the completed-square count; thus the total pair term is −1−2χ(−1). The cubic term is the negative of the character sum, hence a_p. The three terms R_p are the contributions at the excluded roots. Since R_p≤12, [Hasse's bound](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf) gives 8N_p≥p−15−2√p>0 for p≥29 in good reduction.

Here are the small primes and the remaining exceptional prime; the second line gives an explicit passing X:
```
p    3  5  7  11  13  17  19  23  53
X    2  2  5   2   2   3   2  11   2
N_p  1  1  1   1   1   1   2   1  13
```
These counts follow by testing 0≤X<p against the three square sets. The offset 24 is thus one fixed shift that works across every wheel.

## A common start for the whole block

At B a power of two, take the two-low word at depth 2B−1 and the longest single-seam word at depth 2B, and shift their marked sites by the fixed displacement above. Both shorter single-seam prefixes inherit the same phase. Choose H divisible by all odd primes up to the total number of sites in the union (4B+3 is a sufficient count, before removing duplicates), and sufficiently large for positive gaps. The preceding local count and CRT give one common marked residue modulo that odd wheel. Prime 2 is harmless since the shift and all gaps are even. Any larger prime cannot be exhausted by the finite union. Thus the entire combined template is prime-tuple admissible. It need not support two *consecutive-prime* realizations: the two templates can interleave and impose different adjacency marks. No claim is made about that stronger condition.

Three archive lenses: [full Paley trace and its rank blind spot](https://github.com/eliottcassidy2000/math/blob/aa5eebc22549793039b1d5b3fae94607897665f5/research/shannon-paley-elliptic-full-card-rank-blindness.md) separates this local trace from rank; [matching Kummer signs](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) suggest imposing all three tests on one position; [coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) suggests moving one named chart rather than multiplying marginal pass counts.
