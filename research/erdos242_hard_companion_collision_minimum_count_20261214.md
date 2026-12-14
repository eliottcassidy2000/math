# Erdős–Straus: a hard collision raises the minimum full row count to three

The [direct-phase count construction](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) permits counts 1 and 2 on independently chosen minus-phase rows. They do **not** survive a companion collision on the hard progression. The [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) suggests retaining forced factors even when two constructions share their row address. The [anchored torus read](https://github.com/eliottcassidy2000/math/commit/9bd4f01643674cff3635573897109f20deab440a) suggests keeping signed exponent coordinates before reduction.

## An unconditional obstruction, including composite ports

Let d>1 be odd with d≡3 mod 4, set r=2d+1, and take a prime P>r satisfying P≡1 mod 840 and P≡−1 both mod d and mod r. These conditions say r is simultaneously a direct port and the companion of d. Put X=(P+r)/4 and N=PX. A normalized ratio R=F/N represents an unordered decomposition with smallest denominator X exactly when F is a positive divisor of N² and R≡−1 mod r, modulo R↔1/R. Indeed (rY−N)(rZ−N)=N², and Y,Z>X because P>r. All residues used here are units, and inversion has no fixed point in the target phase.

We have 2d|X: d|(P+1)/2, and r≡7 mod 8. Also d≡2 mod 3: d≡0 conflicts with P≡1 mod 3, and d≡1 forces 3|r, which conflicts too. So 3|X. The following three normalized ratios give three different inversion classes:
```
P,   2d,   d²/X.
```
They are eligible: 2d≡−1 and X≡−1/4 mod r, while d²≡1/4. The first is separated by its P valuation. Equality of the last two up to inversion would give X=d/2 or X=2d³. The first is impossible by integrality, the second by 3|X and 3∤2d³. This holds for every compatible composite or prime pair, with no conjecture and no assumption about other factors of X.

## Exact full count on a prime-cofactor shape

Suppose d and r are prime, let K be a squarefree product of odd primes other than d,r, and suppose X=2^a d^b K T with a,b≥1 and T a distinct prime not dividing 2dK. Assume r>2^(2a+2b+2)K²+1, or use the tighter r>2^(a+b+|b−a−2|)K²+1. Then the full count is
```
m=min(a,b),   n=min(2b−1,2a+1);
W = (3m+2−(m mod 2))/2 + (3n−1)/2.
```
For a=b=1 the tighter sufficient bound is r>16K²+1, and W=3. For b=1, W=3 regardless of a (subject to the sufficient modulus bound). For a=1, b≥2 the formula gives W=6.

Proof: write the normalized factor as P^x 2^i d^j ∏_{ℓ|K}ℓ^{k_ℓ}T^z, with |i|≤a, |j|≤b and x,z,k_ℓ∈{−1,0,1}. Since d≡−1/2 and T≡(−1)^(b+1)2^(b−a−2)/K, its unsigned part is
```
2^(i−j+(b−a−2)z) ∏_{ℓ|K} ℓ^(k_ℓ−z).
```
After clearing denominators, both numerator and denominator are at most 2^(a+b+|b−a−2|)K². More precisely all the k_ℓ−z have a common weak sign when z≠0, and the general bound needed for their sum as well as their difference is the displayed bound **plus one**: the product of numerator and denominator is ≤ that bound, and for positive integers A,B, A+B≤AB+1. Thus congruence to either sign can only be equality to +1 over the rationals. This forces k_ℓ=z and i−j+(b−a−2)z=0. The remaining sign condition is x+j+(b+1)z odd.

For z=0 the j interval is [−m,m], giving 3m+2−(m mod 2) choices of (j,x). For z=1 it is [max(−b,b−2a−2), b−2], of the odd length n. Both endpoints require x even, so the count is (3n−1)/2; z=−1 contributes the same. Pairing inverses gives W. The loose bound follows from |b−a−2|≤a+b+2.

## Sharpness in the hard class

For any fixed prime pair d,r=2d+1>7 with d≡3 mod 4, choose K to contain exactly the primes ℓ∈{3,5,7} with r≡−1 mod ℓ. If r>16K²+1, the lower bound three is attained infinitely often **under Dickson**. Choose P≡1 mod 840 and P≡−1 mod d,r, with v₂(P+r)=3, v_d(P+r)=1, and v_ℓ(P+r)=1 for ℓ|K. The 2-adic condition is compatible since r≡7 mod 8. Every odd exact valuation can be fixed by one additional digit. The affine forms P and T=(P+r)/(8dK) on that progression have no fixed prime divisor: at 2,3,5,7,d,r both are units, and every other testing prime exceeds two and sees at most two roots. The forms are distinct, and for large P the cofactor is distinct from all the fixed primes. This argument is for a fixed port pair and does not require infinitely many Sophie Germain pairs.

Unconditional sharp witness: d=131, r=263, P=498672721, X=124668246=2·3·131·158611. The exact count is three. Reproduce by trial division for 131,263,158611,498672721, check the congruences, then enumerate the 3^5 centered tuples with ordered bases (P,2,d,3,T). The six eligible tuples are ±(1,0,0,0,0), ±(0,1,1,0,0), ±(0,1,−1,1,1). No result here asserts every prime input has a successful row, or imposes arbitrary exact counts at other rows of a chosen collision graph.
