# Affine mixed-residue Witt banks need no frontier elimination

The [triangular frontier transfer](https://github.com/eliottcassidy2000/math/blob/60630b69cff2dd5a25ba1b9a3b67123ed5b9ee65/research/hardy-witt-mixed-residue-finite-jet-frontier.md) handles arbitrary original slot pools. Here is an exact decoupling for a different, marked family with genuinely mixed slot residues. Work in the same two-digit ideal regime over odd characteristic p, at shear thickness 1≤r≤p. At fixed total degree D choose a bank of individual opposed-surviving monomials, so a column in tail group k=i+j has first-slot weight n and term x^(n−pi)y^(D−n−pj)J^i K^j. Original slot caps may be enforced when choosing columns.

**Hypothesis.** In each occupied tail group k, all retained column labels satisfy
```
n ≡ alpha_k i + beta_k   (mod p).
```
The slope and intercept may vary freely between groups, including nonzero slopes. Put m_k equal to the number of distinct residues i modulo p among the retained columns of group k. Then the exact simultaneous shear rank is **sum_k min(r,m_k)**. The domain dimension still counts all original monomials, so aliases are not erased before computing the kernel. This is a condition on selected monomials; an unrestricted slot-weight set N need not satisfy it.

## Proof

Normalize as in the [original mixed-residue path calculation](https://github.com/eliottcassidy2000/math/blob/b1e1647b8971b9344b5271f36816e9ff4d0aab7e/research/ramanujan-witt-mixed-bidegree-thickness-two-path-rank.md). Use z=(x+y)/y, the normalized spectator variable W, and the first carry L(z)=z+O(z²). With h(z)=1−z and a nonzero column sign removed, the image has the form h(z)^n (W+L(z))^i W^(k−i) modulo z^r. Both h(z)^p=1 and (1+L(z)/W)^p=1 modulo z^r, the latter computed temporarily over K(W).

For the k-th group put
```
Z_k = h(z)^alpha_k (1+L(z)/W)−1
    = z(W^(-1)−alpha_k)+O(z²).
```
Its columns are exactly W^k h(z)^beta_k (1+Z_k)^i. An ordinary binomial Vandermonde on the distinct residues i gives one independent vector of each initial z-order j=0,...,min(r,m_k)−1. The leading coefficient of such a vector is a nonzero scalar times
```
W^k (W^(-1)−alpha_k)^j = W^(k−j)(1−alpha_k W)^j.
```
This is a polynomial: m_k≤k+1 implies j≤k. Working over K(W) in computing the expression did not allow any new linear combinations; the Vandermonde row operations use only scalars from the ground field K. For a fixed order j the lowest W exponents k−j are distinct across tail groups, and each displayed residual unit has constant term one. These leading polynomials are independent by the least-exponent argument. Taking the least z-order in any hypothetical relation now proves simultaneous independence across every group, even with different slopes.

At r=2 a nonconstant slope with two distinct i residues in group k produces one oblique edge in the [path rule](https://github.com/eliottcassidy2000/math/blob/b1e1647b8971b9344b5271f36816e9ff4d0aab7e/research/ramanujan-witt-mixed-bidegree-thickness-two-path-rank.md); the proof here explains why all higher jets likewise retain a distinct leading endpoint. At zero slope the same argument recovers the [same-residue Vandermonde formula](https://github.com/eliottcassidy2000/math/blob/a2039d2563664b9ae33c03313aa24d10de4a027b/research/weil-witt-pooled-bidegrees-residue-vandermonde.md), even allowing the constant residue to depend on the tail group. The exact rank was cross-checked against direct Taylor substitution for 1,100 affine banks over F₃,F₅,F₇,F₁₁. The old [Rule 90 endpoint marker](https://github.com/eliottcassidy2000/abstract-structures/blob/bb0ca804baa14d72b5106124f8178897be478633/abstract-concepts/collatz-27-rule-90-overlap-depth-127-extreme-marks.md) suggests keeping the leading endpoint, but here independence is over F_p for an actual Witt jet, not binary fold descent.
