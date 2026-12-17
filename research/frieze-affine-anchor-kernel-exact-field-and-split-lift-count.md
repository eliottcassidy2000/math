# Named nonzero anchor reads in a frieze simplex

The [two-port histogram theorem](https://github.com/eliottcassidy2000/math/blob/64e0da1ccbc434d55018d5e11a9b4fad07437532/research/frieze-higher-kernel-two-port-histogram-tomography.md) treats zero anchor reads. Here is the nonzero-anchor extension over a field, and a prime-power extension when the named map splits. It is a marked algebraic model, not a physical equal-area placement result.

Let V have an alternating pairing B and let K be the kernel of the fixed anchor reads. For each of m new columns use the prescribed anchor coset x_i+K (an empty coset gives zero solutions). Write K=W⊕R where R is the radical of the restriction to K and W is nondegenerate of dimension 2h over F_p. Shift x_i inside its coset uniquely along W to obtain z_i orthogonal to W. Keep
```
C_ij = B(z_i,z_j),     ℓ_i(r) = B(r,z_i) for r∈R,
L : F_p^m → R*,       L e_i=ℓ_i,
U=ker L,              t=rank L.
```
The anchor representatives are not new unknowns: they can be chosen by linear algebra from the given data. Changing a representative by r_i in R changes C only by an alternating form that vanishes on U×U. Thus the crucial residual bracket matrix (D−C)|_U, for target D, is intrinsic to the named affine cosets.

**Completion formula.** Let r=dim R and M=binom(m,2)−binom(m−t,2). The number of ordered realizations of D is
```
p^(m r − M + 2h t) · N_h( (D−C)|_U ),
```
where N_h(E) counts linear maps from U into a standard symplectic 2h-space with pullback E. In particular the required test on the interaction is a **restriction to the named kernel U**, not a rank test on the full target or just a count of how many nonzero anchors were requested. This is a concrete rule for combining a marked scalar observation with the hidden interaction rather than keeping every kernel column.

**Proof.** Write the completed columns as z_i+w_i+r_i. The target residual decomposes as
```
D_ij−C_ij = B(w_i,w_j) + ℓ_j(r_i)−ℓ_i(r_j).
```
Choose a basis of the source beginning with t vectors whose L images are independent and ending in a basis of U. In this basis, r↦(ℓ_1(r),…,ℓ_t(r)) is onto. The radical term hits exactly the alternating forms vanishing on U×U: freely set the upper t×t and cross blocks using the evaluations and set the remaining block to zero. There are M scalar outputs and hence p^(mr−M) preimages of every possible radical output. The W-images of the other t source basis vectors are free (p^(2ht) choices); the restriction to U must have Gram E. Each admissible W assignment leaves the claimed fixed number of radical choices. This is also why arbitrary bracket patterns among the ports are allowed in the formula.

**Closed count for N_h.** If rank E=2s, with q=dim U−2s, the count is zero when s>h. Otherwise first choose a symplectic ordered frame of size 2s in the target; then map the q radical basis vectors into a mutually orthogonal subspace of its symplectic complement of dimension 2k, k=h−s. This gives
```
N_h(E) =
  [ ∏_(i=0)^(s−1) (p^(2(h−i))−1) p^(2(h−i)−1) ]
  · Σ_(j=0)^min(q,k) [∏_(i=0)^(j−1) (p^(2k−i)−p^i)/(p^j−p^i)]
                      [∏_(i=0)^(j−1) (p^q−p^i)] .
```
The first product chooses a nonzero vector and an affine pairing-one partner, recursively in the orthogonal complement. The quotient product counts isotropic j-subspaces by sequentially choosing a vector in the perpendicular of the current span but outside that span, then dividing by the number of ordered bases. The last product counts the surjective linear maps onto that chosen subspace. All counts are of ordered columns with a marked anchor, not of gauge orbits.

## What the two-port histogram still misses

In F₃⁴ with symplectic basis e₁,f₁,e₂,f₂, use anchor e₁. Then the zero-read kernel is the same K=<e₁,e₂,f₂> in all cases, with R=<e₁>, W=<e₂,f₂>. On three new columns compare the anchor readings (1,0,0) and (0,1,0). Choose z_i to be the corresponding multiples of f₁, so C=0. These choices have the same two-port histogram for K, and the same rank t=1 of L. Fix D with D₁₃=1 and its other upper entries zero. For L=(1,0,0), U uses source coordinates 2,3 and E is zero, giving **891** completions. For L=(0,1,0), U uses 1,3 and E is a nondegenerate pair, giving **648** completions. Thus even the two-port histogram plus the rank of the affine marks loses the position that the simplex needs. Exhaustive replay over all 27³ triples of K gives 9 target matrices with count 891 and 18 with count 648 in each case; the named 891 positions differ.

## Split prime-power extension

Over A=Z/p^e the same separation works whenever K=W⊕R as modules with B|_R=0 on K, the affine representatives can be shifted by W to become orthogonal to W, and an invertible change of source basis makes the ℓ-list (ℓ₁,…,ℓ_t,0,…,0) with jointly surjective R→A^t. This includes the case of a perfect W and a split anchor-functional block; no freeness of R is required. For U the span of the last m−t source vectors, the count is exactly
```
(|R|^m / |A|^M) · |W|^t · #{ ordered W-columns on U with bracket E }.
```
The same linear-image and translation proof works over A. The remaining homogeneous count is precisely the type determined by the zero-anchor two-port scale histogram for W. In a nonsplit case the submodule U and divisibility of the affine evaluations need not supply a free pivot block, and no claim here reduces them to the displayed formula. Nor does this construct an unmarked Mondrian port.
