# Exact reverse-read budget of a Ferrers diagram with one active cut

This completes the formal single-active-cut question suggested by the [equal-gap obstruction](https://github.com/eliottcassidy2000/math/blob/e73c48f6bd833a2be90e61e050a0ef2930a214b1/research/weil-ferrers-equal-gap-formal-center-obstruction.md) and the [actual affine correction inventory](https://github.com/eliottcassidy2000/math/blob/8f875a0c96e48526c26a06527f041b8cc7f2bd23/research/automorphism-tower-multiheight-variable-depth-central-correction-law.md). Unlike all central corrections, the reads below must commute with **every** symmetry of the abstract center-to-abelianization diagram.

Let p be odd, Z=C_(p^L), A=X⊕Y, X=C_(p^m), and i:Z→A send a generator to p^(m−r) times the generator of X, with 1≤r≤min(L,m). Put n=log_p exp Y (zero if Y=0) and q=min(m,max(n,m−r)). Then
```
equivariant additive reads A→Z  ≅  C_(p^(m−q))
                               =  C_(p^min(r,max(0,m−n))).
```
There is a canonical generator as an additive Hom group: multiply the input by p^q, lift it through i, and multiply the lift by p^(L−r).

## Exact constraints from three formal motions

Let h:A→Z commute with every pair (α,β)∈Aut(A)×Aut(Z) satisfying αi=iβ. Negating Y alone forces h|Y=0, since 2 is a unit. Write h(1_X)=λ in Z/p^L. Independent principal scaling on Z by 1+p^r fixes i, so p^rλ=0. A formal shear from Y to X also fixes i and acts trivially on Z. All images of such shears generate X[p^n]. Thus h must kill X[p^n], i.e. p^(m−min(m,n))λ=0. Taken together, these conditions say exactly
```
λ divisible by p^(L−min(r,max(0,m−n))).
```
Conversely write a general α in blocks relative to X,Y. Compatibility with i equates the long diagonal scalar and β modulo p^r. Since λ is killed by p^r, they commute with h on X. The only possible extra term on Y comes from a map Y→X, whose image lies in X[p^n] and is killed by h. This proves sufficiency without requiring α to preserve the indicated splitting.

For an independent constructive check, p^qA⊂i(Z): the Y-coordinate is killed and q≥m−r. The lift ambiguity is killed by p^(L−r). The resulting map is intrinsic, and on the X generator its value is p^(L−m+q), the smallest allowed exponent. Hence the displayed lift generates all formal-equivariant reads. If i=0, independent negation of Z instead makes the answer zero.

## Old-center action is a separate budget

On Z itself the canonical h satisfies hi=p^(q+L−r). Consequently the induced additive scalar corrections on the old center have precisely max(0,r−q) digits, which may be zero although several independent *values* of the reverse read survive. For example with (L,m,r,n)=(7,5,2,3) the canonical reverse group has length 2, and every read acts trivially on the old center. With (7,5,4,3) it still has length 2, but one digit is visible in the old-center action. If n≥m, the complete obstruction of the equal-gap case follows immediately: the competing cut destroys every formal reverse read, even if it has zero forward signal.

For a finite group G realizing the diagram, an equivariant h gives the central correction g↦g h(g_ab). Except for the degenerate fully split isomorphism with no competing slot, q+L−r≥1 whenever the recipe is nonzero, so all such corrections are invertible. The resulting canonical cyclic corrections have the same order as the displayed additive reads by the principal-unit iteration formula (odd p). This is a group-independent lower bound on the true next center when such a diagram occurs, not an upper bound: actual Aut(G) can fail to realize some formal diagram shears. In particular this does not compute the first complete rung of an arbitrary affine or rotating family.

## Extension: the exact scalar action for any cyclic diagram

The [general formal invariant theorem](https://github.com/eliottcassidy2000/math/blob/7132aeaaf1ea560653c06ded7957f463d375002c/research/euclid-ferrers-formal-center-seam-all-invariant-corrections.md) says that for any i:Z→A, with p^q=exp(A/i(Z)), the fixed maps are precisely those killing A[p^q]. The same lift formula above generates that whole cyclic group even when the center has several active coordinates, and gives its exact scalar restriction.

Indeed suppose the group of fixed maps is nonzero. The unique longest summand has length m>q (two long axes cannot both fit into cyclic i(Z)), and every other summand is killed by p^q. If the mark has valuation v in the longest summand and order p^h on the complement, the theorem gives q≥v+h and q<m. Thus the total image exponent is p^r with r=m−v>h. Lifting p^q times the longest input through i is possible with a coefficient of exact valuation q−v in Z; multiplying by p^(L−r) then gives the primitive allowed output of depth L−m+q. It follows that the lift is an intrinsic generator of all equivariant reverse maps in the general case too, and that its restriction along i is exactly the endomorphism p^(q+L−r) of Z. Therefore the actual scalar restriction of these canonical correcting automorphisms has precisely max(0,r−q) digits, and the kernel has length (m−q)−max(0,r−q). When the formal invariant group vanishes, both lengths are zero. The sole isomorphism exception to the principal-unit parametrization is A=Z with i invertible, where one simply retains the unit scalars.
