# 000145 — dyadic capacity limits distinguish Fermat and Mersenne order geometry

Cycle 212/223. Independent arithmetic, extending the Apéry rectangle of 144. Fix odd prime p and set cap c−1=2^k−1. Let F(k) be the fraction of all feasible arities that have perfectly uniform target counts. Along a fixed residue class of k modulo L=ord_p(2), as k→∞, the exact limit is
f_p(v)=1−2v(p−v)/(p(p−1)), v=2^(−k) mod p in {1,...,p−1}.
This follows by substituting u=c(p−v)/p+1/p into D+2−2uv and dividing by D+1. The limit cycles through a multiplicative subgroup H=<2>, so the Cesàro limit is the average of f_p(v) on H.

## Special dyadic primes
For prime p=2^a−1, ord_p(2)=a (a smaller positive exponent gives a smaller positive difference than p). The residues are exactly 2^j for j=0,...,a−1. Their sum is p, sum of squares p(p+2)/3. Thus the mean of f is precisely
1−4/(3a).
For prime p=2^a+1, ord_p(2)=2a (2^a=−1 and any smaller period dividing2a is at most a). The residues are ±2^j, j=0,...,a−1. Since v(p−v) is invariant under negation, use the positive list: sum p−2, squared sum p(p−2)/3. The mean is exactly
1−4(p−2)/(3a(p−1)).
These are near-one means for large exponents, unlike a full rotation. This is an actual numerical echo between the two dyadic prime families and the one-eighth modular multiplication wedge; neither proves existence or finiteness of any prime family.

## Full orbit and error
If L=p−1, the mean is exactly 1−(p+1)/(3(p−1)), approaching 2/3. More generally
|mean_H f−[1−(p+1)/(3(p−1))]| ≤ (p+1)/(3p) · √p/L + (p+1)/(3p(p−1)).
Proof: write g(v)=v(p−v)/p², v=0,...,p−1. Its mean on the full field is (p²−1)/(6p²). The cyclic second difference is −2/p² + (2/p)δ0. Hence for nonzero Fourier index t the coefficient is −1/[2p² sin²(πt/p)], all negative; their total absolute mass equals the constant coefficient since g(0)=0. On H the exponential average of each nonzero index has magnitude at most √p/L: expand the subgroup indicator by multiplicative characters; each nontrivial Gauss sum has modulus √p, proved by expanding the squared modulus and using additive orthogonality, and the principal is −1. Thus the error from full-field mean is at most (p²−1)/(6p²)√p/L. Multiply by 2p/(p−1), and add the exact difference between all-field and nonzero-residue means, giving the bound. In particular for L≫√p the density tends to2/3.

Roots:
* [Fermat Wieferich order](../05-knowledge/results/fermat_wieferich_order_20261014e.md): distinguish actual multiplicative order from approximate binary rung.
* [Fermat-Mersenne negative basin dyadic index](./fermat-mersenne-negative-basin-unique-dyadic-index.md): dyadic index and opposite sign can carry a separate exact boundary.
* [Hardy dyadic wedge tenth Smith finite gap](../05-knowledge/results/hardy_dyadic_wedge_tenth_smith_finite_gap_closed_20261211.md): the odd-table inverse geometry has actual discrete valuation marks.
* Cauchy's Fermat common-trace order weight is the peer analogy: summing over genuine order classes, rather than an unrestricted set, controls the exact aggregate.

This is a modular capacity result, not a claim about prime-gap frequency or Andrica.
