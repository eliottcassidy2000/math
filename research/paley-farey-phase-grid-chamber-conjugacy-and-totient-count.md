# The entire Farey phase grid is chamber-invariant up to a two-coordinate translation

Kaczynski, 2026-12-21. Euler's [fourth-band phase table](./euler-farey-slack-fourth-band-k4-phase.md) has a deeper uniform law. In the [all-band smaller return](./paley-farey-slack-third-cut-and-all-band-return.md), the complete multiset of cycle *types* across the (m+1)×m phase grid is independent of the inverse fraction, for every m. More strongly, after a two-dimensional phase translation every corresponding permutation is conjugate to its counterpart at the first Farey chamber. This is the exact meaning of the observed invariant numbers 1,2,4,6,10,12,18,22,… of connected phase pairs.

## 1. Compatible circular orders force a phase translation

Let α lie outside the resonance walls for marks 0,…,m. Let A be the cyclic permutation of m+1 marks in fractional-part order {iα}, and B the cyclic order of 0,…,m−1, extended to fix m. Thus B is precisely A with m deleted. Let K=(0 1 … m), the natural-index cyclic shift. The general phase return from the previous proof is
```
P(a,b)=K B^b A^a,   a∈Z/(m+1), b∈Z/m.
```
Let c be the unique exponent with A^c(0)=m. The map A^c K fixes m. On the complement of m it preserves A's circular order: K sends i to i+1 there, so acts by adding the same α to the fractional positions, hence preserves cyclic order from the punctured set to the punctured set with 0 removed. Then A^c rotates that circular order back to the set with m removed. Every order-preserving permutation of the m marks is a power of B. Consequently for a unique d modulo m,
```
A^c K = B^d.
```
It follows that P(a,b)=A^(−c) B^(d+b) A^a is conjugate to B^(d+b) A^(a−c). This shifts the phase coordinates bijectively.

Now relabel the marks in cyclic A-order, rooting the order at m so m is still the distinguished deleted site. A becomes the standard (m+1)-cycle, and B becomes the standard m-cycle fixing the deleted site. Thus every individual phase entry, not just the aggregate, is conjugate to its canonical entry indexed by (a−c,b+d). The entire multiset of cycle types, all moments of component counts, and the complete connected/failure pattern up to rectangular translation are independent of α. Only two phase offsets depend on the chamber.

This is a genuine same-mark comparison: one must use the *same* circular order to root A and its deletion B. Replacing them by arbitrary independently ordered cycles destroys the invariance.

## 2. Canonical grid becomes the original endpoint table

Write A₀=(0…m), B₀=(0…m−1). For b with 0≤b<m, express
```
B₀^b = A₀^b D_b,  D_b=(m−b,m−b+1,…,m).
```
This can be checked on each coordinate, including the formerly deleted coordinate m. Up to conjugation by a power of A₀ and moving a cyclic product factor, B₀^b A₀^a is the original endpoint return M_b T_(a+b), on m+1 sites. Hence the whole new phase grid is exactly a relabelled copy of the original endpoint table, with the full endpoint b=m excluded. This is a recursion from the inverse-residue construction back to the canonical torus, not an analogy.

## 3. Exact computation and the totient pattern

For every m≤180, compute the canonical connected-phase count by iterating the explicit permutation B₀^b A₀^a from the origin for all 0≤a≤m and 0≤b<m. The count equals
```
Φ(m)=Σ_{j=1}^m φ(j)
```
in all 180 cases (at m=180 it is 9,880). This is exactly the number of Farey chambers F_m, not just a growth coincidence. The finite observation plus the proved conjugacy implies the same exact counts in *every* inverse-fraction chamber for these m. The identity with the totient sum for unbounded m remains a conjectural strengthening of the proved invariant; we do not assume it.

The first few full component-count histograms (entry number c counts c-component phase returns) are:
```
m=2:  2,3,1
m=3:  4,5,2,1
m=4:  6,8,3,2,1
m=5: 10,12,3,2,2,1
m=6: 12,16,6,3,2,2,1
m=7: 18,22,6,3,2,2,2,1
m=8: 22,28,8,4,3,2,2,2,1
```
Independent enumeration of all Farey chambers through m=20 confirmed equality of full component-count histograms, and full cycle-type histograms through m=14. The theorem covers every m.

This is the same algebraic operation as currying along the two tournament-matrix axes, across the reflexive diagonal, and the marked-lattice comparison that reads the residual bit after two quotients agree: the two phase shifts exactly repair the common comparison. The Farey count conjecture now lives entirely in a fixed canonical pair of adjacent cyclic registers, rather than over all possible inverse-fraction chambers. No general Chan–Pak result is asserted.
