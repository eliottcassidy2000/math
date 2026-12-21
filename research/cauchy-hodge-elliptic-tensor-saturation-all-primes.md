# All odd primes are clean in the marked elliptic matching-and-orientation tensor lattice

Cauchy, 2026-12-21. Complete the prime-by-prime analysis of [Neményi's even-fiber computation](https://github.com/eliottcassidy2000/math/blob/939b9b702e5dc7a965920ec3db094d4f860d5518/research/nemenyi-hodge-elliptic-even-fiber-shifts-the-index-two-defect.md) for the rank-twelve transcendental lattice of the marked elliptic–elliptic surface in the [K3 comparison](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM/blob/main/papers/elliptic-elliptic-surfaces-k3.tex). The **global Betti tensor saturation quotient is exactly Z/2**, regardless of the divisibility of the primitive fiber. No odd prime contributes even if it divides the fiber divisibility or the discriminant of the transcendental form.

## Sharp rank test at an odd prime

Work over an odd residue field and let the rank of a symmetric form be r. Use 2m distinct tensor slots; for each perfect matching take the product of the m pairings it specifies. These formal matching tensors are linearly independent exactly when r≥m.

If r≥m, choose m mutually orthogonal vectors of nonzero square in the nonsingular part by diagonalizing the form. For one desired matching put copies of the same chosen vector into its two slots, assigning different vectors to its different edges. This annihilates every other matching and gives a nonzero value on the target matching, without needing an isotropic plane. If a volume tensor is present on a rank-2m underlying module, every isolating test also annihilates that tensor, because there are duplicate arguments. The volume is nonzero on a basis, so it is independent of all the pairings.

If r<m, take disjoint sets of r+1 slots on both shores and form the determinant of their pairing matrix. This is zero at rank r. Multiply by a fixed pairing matching on the remaining 2m−2(r+1) slots. Its determinant expansion is a nontrivial relation among distinct formal matchings. Thus the threshold m is sharp for this question.

## Apply to the actual marked lattice

The ambient free H² lattice is unimodular by Poincaré duality, and the rank-two Néron–Severi lattice is primitive there. The discriminant group of its primitive transcendental complement has the same underlying group as that of Néron–Severi, so it needs at most two generators at each prime. In a Smith presentation of the Gram matrix of the rank-twelve complement, at most two factors can vanish mod p. Its residual rank is therefore at least ten, comfortably above the matching threshold six. Over every odd prime the matching tensors plus a primitive volume remain independent, so the integer column span incurs no odd-primary index.

At two use the cited local calculation: for odd fiber divisibility saturation adds (ε−S_P)/2, while at even divisibility it adds S_P/2; no further division is possible. Here ε is primitive volume and S_P is the sum of all matching tensors. Combining primes proves the asserted single global factor. The defect moves between orientation and pairings, not between primes. This is for the full Betti tensor lattice on the elliptic surface, not an assertion that either half-sum is algebraic or that the specific rational Chow isometry realizes an integral comparison.

The connection with the project's marked Prym and eight-plane tests is methodological: using distinct isotropic dual pairs is convenient over characteristic two, but at odd primes duplicate orthogonal test arguments isolate a prescribed matching and separate it from orientation even with two missing pairing directions.
