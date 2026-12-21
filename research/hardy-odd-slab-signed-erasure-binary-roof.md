# Signed odd-length erasure roof by the binary digits of the radius

[Parmenides's anticode reformulation](https://github.com/eliottcassidy2000/abstract-structures/blob/efe743c507b866cab5527a71ae7b461bef6fdd93/concepts/curvature-and-duality/odd-slab-signed-one-erasure-anticode-roof.md) turns one erased read with unknown calibration into a projected cube anticode with XOR zero. This determines the exact largest compatible number of names for two infinite classes of odd read lengths, and leaves only one admissible size in doubt otherwise.

Take q=2r+1 fixed queries, r≥3, and let N(q) be the largest number n≡2 mod 4 of coordinate names admitting the bank. This congruence is the odd-slab condition. Put M=2^(2r−1)−binom(2r,r)/2 and let s₂(r) count binary ones. Then:

| Binary condition on r | Maximal compatible number of names |
|---|---:|
| s₂(r)=1 | M−3, exact |
| s₂(r)=2 | M, exact |
| s₂(r)≥3 | either M−6 or M−2 |

For example, seven reads handle 22 names, nine handle **90**, eleven handle **386**, and thirteen handle **1,586**. At fifteen reads the only remaining ambiguity is 6,470 versus 6,474. These are largest-name statements, not a claim that all smaller admissible sizes have a bank at the same budget.

## Decode in the projected cube

Choose the even-weight word of each antipodal pair of odd length q and delete its final parity bit. The resulting length-2r collection P must have diameter at most 2r−2 and XOR zero. By [Kleitman's diameter bound](https://www.sciencedirect.com/science/article/pii/S0021980066800273), |P|≤M, the radius-(r−1) ball size. That ball B gives a starting bank. Its column parity is a binomial partial sum; XOR(B) equals α times the all-ones vector with
    α = binom(2r−2,r−2) mod 2.
By Lucas, α=1 iff (r−2)&r=0, which for r≥2 holds precisely at powers of two. Also v₂(binomial(2r,r))=s₂(r), by the binary digit-sum formula for factorials. Therefore M≡2 mod 4 when s₂(r)=2 and M≡0 mod 4 when s₂(r)≥3.

At a power of two r≥4, binom(2r,r)/2≡3 mod 4: in its product ∏_(1≤j<r)(r+j)/j of odd rational units, the j=r/2 factor is 3 and all others are 1 mod 4. Thus M≡1 mod 4, and the compatible ceiling is M−3. Partition the 2r positions into blocks of lengths r−1,r−1,2 and remove the three block indicators from B. They were inside B and their XOR is the all-ones vector, so the survivors have XOR zero and attain the ceiling.

When s₂(r)=2, use the whole ball. When s₂(r)≥3, remove e₁,e₂,e₁+e₂ and e₃,e₄,e₃+e₄. Their XOR is zero; this gives the compatible M−6. The only larger compatible count ≤M is M−2. It cannot come from deleting two points from any radius-(r−1) ball: the XOR of distinct deleted points is nonzero, whereas for an even retained size translation of the center cannot change XOR. This leaves a near-extremal anticode question, not a proof that M−2 is impossible.

In all constructions the physical columns are nonconstant and even. They can be chosen without repeats: the balls retain enough singleton, pair and three-coordinate indicators to distinguish the coordinate columns and the appended parity column. In the six-deletion case, in particular, a pair using any fixed coordinate can be chosen outside the four affected coordinates to separate it from any other column; an unaffected singleton distinguishes coordinate and parity columns. The zero word remains. Thus the probes are legitimate even pools, not unconstrained abstract Boolean questions.

The explicit q=7,9,11,13,15 projected banks were checked directly for cardinality, XOR and diameter. Their parity correction is independent of the slab's intrinsic sign-reversal symmetry.
