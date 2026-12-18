# Sharp single-cluster polynomial factor in the Witt jet model

[Euler's cluster exponent](https://github.com/eliottcassidy2000/absolute-shtuka/blob/903201c17e49aff4c8b6bf0dde1091533721ece5/sources/frobenius-witt-large-cluster-jet-exponent-lower.md) admits a sharp correction: the polynomial factor is exactly one power of depth if 3 divides the cluster size, and absent otherwise. The same proof works with fewer jet slots than cluster points as long as the total cluster weight is strictly subcritical.

Let a three-coordinate polynomial F have d independent Haar coefficients over a complete DVR of residue order q; let s>=1 nodes be pi^c u_i (c>=1) with pairwise distinct rescaled residues. Define
```
J_s(c) = E prod_i ||F(pi^c u_i)||^(−2)
E_s = sum_(j>=1) max(2s−3j,0).
```
If 2s<3d, then for constants independent of c and the separated offsets,
```
J_s(c) is comparable to q^(E_s c) (c+1)^[3 divides s].
```
The lower bound holds even with the primitive shell imposed. Thus a quartet contributes order q^(7c), not q^(7c) times a power of c; a sextet contributes order (c+1)q^(15c). This is for the single-cluster marginal, and does not claim a comparable upper bound when additional nodal factors are imposed on the same polynomial.

## Newton loss, including the sparse-coefficient regime

Expand each inverse-square weight upwards by summing q^(2t_i) over thresholds t_i<=v(F(lambda_i)). In every decreasing threshold order, expose just the first min(d,s) Newton coefficients. At the ith exposed node the new scalar factor in the evaluation has valuation (i−1)c, so conditional success at threshold t_i costs at most q^(−3(t_i−(i−1)c)_+). Omitting the still untested nodes only increases this bound. For any threshold assignment let b(h)=#{i:t_i>=h}. Summing weight and costs by depth h gives exponent
```
T = sum_(h>=1) f_j(b(h)),  j=min(d,ceil(h/c)),  f_j(b)=2b−3 min(b,j).
```
Since 2s<3d, for all j beyond the positive bands the maximum is at b=0, uniquely except on the single possible band where 2s=3j. This makes even the infinite tail summable and allows s>d.

## Count the near-optimal thresholds, not all thresholds below the cutoff

Set L=c times the number of integers j>=1 with 2s>3j, and U=L+c if 3 divides s and U=L otherwise. The optimal exponent is E_s c. At positive depths h<=L the maximizing b is uniquely s. For L<h<=U, only b=0 or b=s maximize it. For h>U, only b=0 maximizes. Every forbidden integer occupancy loses at least one exponent unit.

Let P=E_s c−T be the total loss. It pays for every height at which occupancy is forbidden. Thus (L−min_i t_i)_+<=P and (max_i t_i−U)_+<=P. In the possible tie band it also pays for every height strictly above the minimum threshold and at or below the maximum. Set the anchor a by clipping min_i t_i to [L,U]. Every threshold is then in [a−P,a+2P]: below the anchor only the early deficit can contribute; above it the partial occupancy inside the tie band and the late deficit each cost at least one per height. There are at most (U−L+1)(3P+1)^s such threshold assignments, up to the harmless finite number of name orderings. Summing q^(−P)(3P+1)^s proves the sharp upper bound. An auxiliary exact replay checked these anchor inequalities on 64,800 threshold assignments spanning both kinds of band and s>d.

## Matching lower bound and the primitive boundary

Put k=L/c. If there is no tie, require A_k primitive and v(A_i)>=(k−i)c for each i<k, in the ordinary monomial coefficient frame. All nodal valuations are >=kc and this gives the claimed q^(E_s c) contribution with positive constant. If there is a tie (so 2s=3(k+1)), use each h=0,...,c separately. Require A_(k+1) primitive, v(A_k)=h, and v(A_i)>=(k−i)c+h for i<k. The index k+1 is <d by the strict subcritical assumption. All evaluations have valuation at least kc+h. The mass costs 3(k+1)h extra and the nodal weight gains 2s h, exactly canceling, so the c+1 disjoint primitive events each contribute a fixed multiple of q^(E_s c).

Contrast 2s=3d, with *all* nodes a uniform cluster and no other nodal factors. The unconditioned integral diverges (the common factor of all d coefficients can deepen indefinitely at no net cost). The primitive slope is instead exactly K_d(q) q^(3d(d−1)c/2) by the [critical frame covariance](https://github.com/eliottcassidy2000/math/blob/b00d6e04f77ae45b3a2cbff7639cb98a222c4e0e/research/frobenius-witt-critical-projective-transport-product-law.md). The all-node tie is cut off by the primitive requirement rather than producing another depth factor.

## Archive transfers

* [Word-stratified Hall arrivals](https://github.com/eliottcassidy2000/math/commit/2cba7c8913bd7820dadb8d48e381fd24a1911b80): the full depth profile, not the marginal of each node, prices a common feasible nesting.
* [Motzkin window-graph and slab split](https://github.com/eliottcassidy2000/math/commit/1ebc089eac3921a28c77e32c4cbcb57be18afd0b): distinguish the optimal threshold path from near-optimal paths. The aggregate loss anchors all near-optimal paths in a short interval.
* [Heisenberg/frustration experiments](https://github.com/eliottcassidy2000/math/commit/5da54c5f2b8fa91855385a1c3b7fb8c3e525a346): use a structured integral shadow without identifying scalar edge data with the full arrangement. Here the common Newton order records nested active node sets. The archived proposed symplectic analogy is not assumed in the proof.
