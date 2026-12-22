# Higher p-adic field-automorphism index forces a nested conductor ladder

2026-12-22. Extend [Shannon's full Paley(p^p) theorem](https://github.com/eliottcassidy2000/math/commit/285ed62110b7a94bb9871729a43f4219a91878f2) and Euler's order-p fixed-subfield observation into simultaneous extra p-power factors. The full Paley(27) case was solved in the cited work; this proof covers a genuinely higher p-adic index.

Let p≡3 mod4, d odd, n=p^d, a=v_p(d)≥1, 1≤k<n, b=v_p(k). Work with the natural exterior augmented simplex complex on F_(p^d) and a scalar retraction P:C_k→ker∂ restricting there to λ id. The [Carlitz–McConnel theorem as proved by Bruen–Levinger](https://doi.org/10.4153/CJM-1973-113-4) identifies the full Paley tournament stabilizer with square-multiplier affine semilinear maps. One can equivalently state the theorem for that explicit action. Its p-Sylow is A⋊⟨F⟩, all additive translations and the unique field subgroup of order p^a.

**Theorem (over any commutative coefficient ring R).** For any integer s with 1≤s≤a, if
```
d−b ≤ p^(a−s+1)−1 ,
```
the scalar-retraction ideal is contained in p^(d−b+s)R. In all cases the free translation restriction forces p^(d−b)R, and coset averaging plus full invariant wedge gives the upper construction p^min(d,d−b+a)R. Thus for b≥d−p+1, the entire additional p^a factor is NECESSARY and the ideal is exactly p^(d−b+a)R. The new hierarchical threshold for extra s is d−p^(a−s+1)+1, not only the first extra factor.

## Proof: control every short orbit, not just the minimal one
For any orbit of k-subsets under the Sylow P, incidence counting with transitive vertices makes its cardinality at least p^(d−b), with exact p-exponent d−b+t for some integer t≥0. Orbits with t≥s already contribute multiples of p^(d−b+s) to the trace. For t<s we must prove that their common diagonal value is divisible by p^(s−t).

Fix a subset S in such an orbit, H its set stabilizer. Then |H|=p^(a+b−t). Its orbits on S cannot all have cardinality divisible by p^(b+1), because |S| has valuation b. Thus some vertex x∈S has stabilizer K=H∩P_x of order at least p^(a−t). The full P_x is cyclic of order p^a. Let the projection of H to the field subgroup have order p^h, so a−t≤h≤a. Then the translation subspace W=H∩A has dimension a+b−t−h, is invariant under the order-p^h field automorphism, and S contains x+W.

Write N=F_h−1 for that automorphism minus identity. On the d-dimensional additive vector space, N has nilpotent Jordan blocks ALL of length p^h: N^(p^h)=0 and its kernel is the fixed subfield of dimension d/p^h, forcing the entire Jordan inventory to have this length. The induced operator on V/W is nilpotent of dimension D=d−b+t−a+h, so N^D V⊆W.

Let j=a−s+1. The fixed vector space of the unique field subgroup of order p^j is ker(N^(p^(h−j))) = im(N^(p^h−p^(h−j))) by the uniform Jordan type. This entire fixed subfield belongs to W: indeed D=d−b+h−(a−t), and our hypothesis gives
```
D ≤ p^j−1+h−(a−t)
  ≤ p^(h−j)(p^j−1)
  = p^h−p^(h−j).
```
The second inequality follows from h≥a−t≥j and geometric growth. Thus the entire affine fixed set of the order-p^j subgroup of the cyclic stabilizer P_x, centered at x, lies inside S.

That subgroup is contained in K because a−t≥j. Every vertex outside S has K-stabilizer of order at most p^(j−1)=p^(a−s), since otherwise it would be fixed by the unique order-p^j subgroup. Consequently every K-orbit outside S has length divisible by p^(s−t).

Read the S-minus-x coefficient in ∂P(e_S)=0. It is the diagonal d(S) (up to its common orientation sign) plus the replacement terms where x is replaced by a vertex outside S. The group K fixes x and preserves S. The signed replacement terms are constant on each K-orbit by equivariance (all relevant stabilizer permutations have odd order, hence positive sign). Every such orbit has length divisible by p^(s−t); therefore d(S)∈p^(s−t)R. This supplies precisely the missing factors for each short subset orbit. On summing the diagonal, tr P lies in p^(d−b+s)R; tr P=λ binom(p^d−1,k), and that binomial is a p-unit by Lucas. Bezout gives the claimed lower ideal.

For upper construction use the free translation subgroup's exact p^(d−b)-scaled retraction, summed over the full group's index d(n−1)/2, and combine with the n-scaled full invariant wedge. Since the gcd of their integer scalars is p^min(d,d−b+a), this works over arbitrary R. When b≥d−p+1 (take s=a), b≥a and the lower and upper agree.

## Example: the extension-degree-nine Paley tower
For p=3,d=9,a=2, n=19683, b=0 costs exactly 3^9. For b=1 the first extra factor is forced and the ideal is still 3^9. For b=2,...,6 the ideal is bounded above and below by neighboring p-powers (construct p^(11−b), necessary p^(10−b)). At b=7 and8 the exact costs are 3^4=81 and 3^3=27. These last denominators are two powers of 3 more than the free translation subgroup. For intermediate b, do NOT interpret the remaining factor gap as settled.

This extends the published a=1 fixed-subfield conclusion rather than repeating it, because all orbit lengths up to s−1 above the minimum must be audited together. If b≤d−p^a, this argument only gives the semiregular lower bound; no extrapolation is asserted.

## Three archived connections
- [Rule90 unit Frobenius seed coset filtration](https://github.com/eliottcassidy2000/math/blob/829d27b5c8c2972168a1d7bc24961bc2c4960e50/research/rule90_unit_frobenius_seeds_exact_coset_filtration_20261214.md) removes one address layer per coefficient digit. The present ladder counts actual fixed subfields that must have been included before a corresponding denominator layer can be forced.
- [Artin extreme carries in specified subfield residues](https://github.com/eliottcassidy2000/math/blob/829d27b5c8c2972168a1d7bc24961bc2c4960e50/05-knowledge/results/artin_carry_extremes_uniform_fixed_subfield_residue_20261210.md) reserves one entire subfield block. Here a whole affine fixed subfield must be in the same marked face; individual residue agreement is weaker.
- [Graph nilpotent Jordan-shape law](https://github.com/eliottcassidy2000/math/blob/829d27b5c8c2972168a1d7bc24961bc2c4960e50/05-knowledge/results/hadamard_graph_nilpotent_jordan_shape_probability_20261212.md) separates the actual Jordan inventory from power cutoff. The uniform field-automorphism block inventory is exactly what makes ker=im in this proof.

This is a finite equivariant-precision result, motivated by the marked decoder distinction of [Poveda's manuscript](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), not an absolute shtuka or set-theoretic forcing theorem.
