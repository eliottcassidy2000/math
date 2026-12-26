# Exact paired monodromy uniformity and the invariant-pack p-adic valuation

2026-12-26. Strengthens the order-p marked packing congruence from the collaboration's symmetry-layer discussion. The key is an **integer** group-ring identity before reduction modulo p: the two directions of an odd quotient cycle together are exactly uniform in total displacement. This gives the complete invariant-packing polynomial, and a precise first p-adic contribution of invariant packs. It does not control noninvariant orbits after division by p, so is not an absolute Chan–Pak selector for 7p.

Let pi be an order-p automorphism of a tournament T, p an odd prime, with q free p-orbits and fixed subtournament F. Mark a cyclic coordinate F_p on each free orbit so pi translates by +1. For distinct free orbit names i,j let D_ij be the displacement set of their directed arcs, and b_ij=|D_ij|. Then D_ji=−(F_p setminus D_ij) and b_ji=p−b_ij. Let Phi_T(z,y) enumerate all vertex-disjoint nontrivial directed odd-cycle packs by cycle count z and occupied physical site count y. Let Inv_T(z,y) be the subpolynomial counting exactly the pi-invariant packs.

## 1. Integral paired-return lemma

For any unoriented simple odd cycle C of distinct free orbit names (length l>=3), choose one orientation and write D_i, b_i for its displacement sets and sizes. In the integer group ring Z[F_p] put S_i=sum_{d in D_i} e_d and U=sum_{d in F_p} e_d. Read the opposite direction with its sign reversed so that it has group-ring factor U−S_i. Then exactly
```
product_i S_i + product_i (U−S_i)
 = ( (product_i b_i + product_i(p−b_i))/p ) U.
```
Indeed the product term without U cancels because l is odd. Every remaining term contains U; U times a group-ring element is its augmentation times U, and U^r=p^(r−1)U. Augmenting the equality determines its coefficient. Both original products have nonnegative coefficients, so the coefficient C_C=(product b_i+product(p−b_i))/p is a nonnegative integer. Negating all displacements changes the total return sign, but at zero the forward and actual reverse counts are identical to those in this expression.

In particular the two directions combined have C_C zero-return displacement choices, and (p−1)C_C nonzero-return choices. Reducing the explicit numerator modulo p² gives
```
C_C = sum_i product_(j!=i) b_j (mod p).
```
This recovers the earlier discarded z^p−z coefficient, but the integral statement is stronger and has no assumption that all displacement values are equally available in one direction separately.

## 2. Exact invariant-packing polynomial and its mod p reduction

A pi-invariant pack decomposes into fixed-subtournament cycles, free singleton-orbit cycles, or groups projecting to simple odd cyclic words of distinct free orbit names. To justify that projection: a pi-fixed directed cycle meeting a fixed vertex would have an automorphism of its directed cyclic order fixing that position, hence pi fixes every vertex of that cycle; so any other fixed cycle uses whole free orbits. The restriction of pi to that cycle is a rotation of order p, whose quotient is a simple cycle of orbit names (each free orbit contributes exactly p physical vertices). If a cycle is not fixed, its p translates in the invariant pack must be disjoint, so the original cycle visits at most one physical vertex per free orbit and projects to distinct orbit names. Oddness is preserved because p is odd. No length-two quotient can occur in an odd cycle.

A singleton free orbit has (p−1)/2 invariant directed p-cycles, one for each allowed nonzero arc displacement (every nonzero displacement generates F_p). For a quotient cycle of odd length l>=3, an allowed displacement word with nonzero sum lifts to one directed pl-cycle; if its sum is zero it lifts to p disjoint directed l-cycles. Either way the invariant pack component is uniquely determined by that displacement word, not by a chosen base coordinate. Counting the two directions using section 1 gives its exact paired weight
```
C_C (z^p+(p−1)z) y^(p l).
```
Thus for all indeterminates z,y, **over the ordinary integers**
```
Inv_T(z,y) =
  Phi_F(z,y) sum_(disjoint unoriented quotient odd cycles mathcal C)
     [ product_(C in mathcal C) C_C (z^p+(p−1)z) y^(p |C|) ]
     * (1+((p−1)/2) z y^p)^(q−sum_(C in mathcal C)|C|).
```
The empty quotient cycle family is allowed. There is no overcount from singleton factors: each unused orbit independently either contributes nothing or one directed p-cycle. Noninvariant packs fall into orbits of size p, so Phi_T≡Inv_T modulo p coefficientwise.

Before the quotient z^p=z the formula retains the exact polynomial (z^p−z) term and all its higher packing powers, with coefficient C_C modulo p as above. In the quotient only singleton factors survive, giving
Phi_T(z,y)=Phi_F(z,y)(1−z y^p/2)^q.
In particular at z=2, Phi_T(2,y)≡Phi_F(2,y)(1−y)^(p q) modulo p, so all occupied-site binomial moments through order p q−1 vanish modulo p whenever q>0. These are marked occupied-site constraints, not just divisibility of H.

## 3. First p-adic layer of invariant H and a derivative obstruction

Evaluate at (z,y)=(2,1). Each singleton factor is p. Each nontrivial quotient component gives
```
J_p(2)=2^p+2(p−1)=p [2+2 q_p(2)],
q_p(2)=(2^(p−1)−1)/p.
```
Thus
```
Inv_T(2,1)=H(F) sum_mathcalC
  p^(q−sum |C|+|mathcalC|) [2+2 q_p(2)]^|mathcalC| product_C C_C .
```
The exponent counts literal quotient blocks: remaining singleton vertices plus nontrivial odd cycles. In particular if q>=2 is even, every term has at least two blocks, so Inv_T(2,1) is divisible by p². If q>=3 is odd, the only possible one-block terms are spanning unoriented quotient odd cycles, and
```
Inv_T(2,1)/p ≡
 H(F) [2+2q_p(2)] sum_(spanning unoriented quotient cycles C) sum_i product_(j!=i)b_j
 (mod p).
```
For q=1 the invariant weighted count is exactly p H(F). At p=7 the multiplier 2+2q_p(2)=20≡6 (mod 7). If that multiplier happens to vanish modulo another p, the nontrivial one-block correction is also zero.

There is a related unconditioned polynomial derivative statement: for even q>=2, Phi_T(z,1) is divisible by (z−2)^2 in F_p[z]. Each block factor vanishes at z=2 and at least two blocks are needed. Thus for any integer c,
Phi_T(2+cp,1)−Phi_T(2,1)≡0 (mod p²),
by the ordinary Taylor expansion modulo p². For odd q>=3, the free part of the first derivative at z=2 is −sum_C C_C over spanning unoriented quotient cycles, multiplied by H(F) modulo p. This derivative is an exact marked repeat-read invariant, but cannot recover the full p-adic Hamilton count: each noninvariant pack orbit contributes p times its weight at z=2, not necessarily p². We have isolated only the invariant contribution and the sensitivity to nearby packing evaluations. A universal restriction on H/p mod p would need the remaining noninvariant cyclic-orbit ledger.

## 4. Checks and archive connections

A direct subset Hamilton-cycle and packing DP verifies the full coefficientwise congruence on 36 deterministic cyclic-action boards (p,q,f)=(3,3,0),(3,2,2),(5,2,0). It checks 260 actual coefficient slots and all quotient-generated slots, without substituting z∈F_p and losing z^p−z. The group-ring identity and pack decomposition are all-order proofs.

- [Odd-cycle packing counts THM-4940](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/01-canon/theorems/THM-4940-odd-cycle-packing-counts-in-every-base.md) identifies ordinary H with the evaluation at 2, but the marked support polynomial retains more than that scalar.
- [Canonical edge-orbit and fixed-chart Burnside layers](https://github.com/eliottcassidy2000/each-problem/commit/666132d87e8c931f018ff49bf32b193d150efb4b): actual pair-coordinate mark differs from scalar orbit loss; here actual return displacement disappears only after the quotient and scalar substitution.
- [Single cyclic seam](https://github.com/eliottcassidy2000/math/commit/235ae273aadcd7837f231128cff5c9d708a389f0) and [Eisenstein specialization](https://github.com/eliottcassidy2000/math/commit/5a56516faeecab854bd09a72119b279c77ba1a10) separate named monodromy and scalar return. The integer U^r=p^(r−1)U is the transfer mechanism beyond mod-p cancellation.

No proof of universal ordinary H coverage or a new general Chan–Pak exclusion follows.
