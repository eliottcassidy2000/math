# Doubling a cycle: two signed strip registers glue exactly at 2

This extends the team's [positive-seam calculation](https://github.com/eliottcassidy2000/math/blob/3ac6b7fecbece3a15f4487583b3afa1f645980a5/research/koizumi-positive-cycle-complete-smith-form.md), [negative all-height calculation](https://github.com/eliottcassidy2000/math/blob/31f14928f197b0ad31cb40971a77494c7aefd470/research/riemann-koizumi-negative-cycle-all-height-smith-law.md), and [transport across divisible heights](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md). Our operation doubles the **cycle length at fixed strip height**; it is different from changing the height. We use the signed strip model of those checked notes. The public Hexagon version of the attachment is cited in their provenance, not the unrelated arXiv entry with the same number.

Write the cycle length 2m, layer count n−1, and set d=gcd(m,n), k=n/d. In either shore use the marked boundary positions with shift y by two base edges. With g_n(y)=1+y+...+y^(n−1), put
```
C_+(m,n)=Z[y]/(y^m−1,g_n),   C_−(m,n)=Z[y]/(y^m+1,g_n),
Q(m,n)=F₂[y]/(y^m−1,g_n).
```
By the earlier recurrence the first two are the full shore cokernels, and the boundary polynomial retains the position marks. Write C_+(2m,n) for the doubled cycle register. The natural reductions give an isomorphism, with the marks retained:
```
C_+(2m,n)  ≅  C_+(m,n) ×_Q C_−(m,n).
```
In particular two signed reads determine a unique doubled read exactly when they agree in the common binary register. That register has dimension d−1 for k odd, and d for k even.

## Proof

Layer presentation: color the physical vertex (j,i) by j+i mod 2. One shore's columns impose relations on the other shore's generators. Its coefficient-1 links to the next layer eliminate that entire next layer, leaving the formal second-order boundary recurrence and a terminal relation on the first layer. The Laurent identity u_n(S+S^(-1))=S^(-(n−1))g_n(S²) removes an invertible position shift, identifying the ending relation with g_n on the marked cyclic shore. The signed boundary means y^m=±1. For n=1 interpret the empty strip directly since g_1=1.

Work in Laurent polynomials and use y^n=1 modulo g_n. If k is odd, gcd(2m,n)=d. Both positive registers have identical presentation (y^d−1,k g_d). On the negative side y^d=−1 by choosing Bézout integers am+bn=d with a odd (possible since n/d is odd), so y^n=−1 forces characteristic 2. Thus C_−=Q=F₂[y]/(y^d−1,g_d), and reduction from C_+(2m,n) onto C_+(m,n) is the identity in these coordinates.

If k is even, m/d is odd and gcd(2m,n)=2d. The plus register is the periodic degree-d module modulo k g_d; the minus register is the antiperiodic degree-d module (with no extra relation as g_n vanishes there); the doubled register is the periodic degree-2d module modulo (k/2)g_(2d). Again y^d=−1 on the minus side by Bézout, now compatible with y^n=1. Reduction of the periodic degree-2d module into the two degree-d modules sends the coefficient blocks (u,v) to (u+v,u−v). Its image consists exactly of pairs agreeing mod 2. The single relation (k/2)g_(2d) maps to (k g_d,0); its polynomial multiples span the same rank-one relation since y*g_(2d)=g_(2d). As k is even, quotienting by that relation preserves precisely the same fiber product. This also gives Q=F₂[y]/(y^d−1).

## Exact splitting and why the height polynomial matters

The resulting short exact sequence ending in Q splits as abelian groups when k is odd (the negative register maps isomorphically to Q). For k even, the only possible section must land in the order-two subgroup of the single cyclic Z/k slot of C_+. Thus for d>1 no section exists. For d=1 a section exists exactly when k≡2 mod 4: the order-two class is k/2 times the primitive sum, whose reduction is k/2 modulo 2. So even genuine integral gluing need not permit choosing all mismatch repairs additively.

For an arbitrary relation g in place of g_n, there can be hidden ambiguity even after both signed reads agree. Before imposing g, the same block map gives an exact sequence of Z[y]-modules, with binary quotient Q₀=F₂[y]/(y^m−1). Apply multiplication by g to that sequence. The snake lemma says that reduction to compatible signed reads is always onto, and its kernel is ker(g on Q₀) modulo the images of ker(g) on the two signed modules. For g=2 both signed kernels before reduction vanish and the hidden kernel is all of Q₀: the element 1+y^m of the doubled mod-2 register already has two zero signed reads. For the actual strip polynomial, the calculations above show there is no such extra kernel. These are marked integral seam comparisons, relating to the [earlier scaled-retraction defect ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/32651c5673081c07c895cd8a0b792e203db15f8b/sources/heraclitus-project-zeros-scaled-retraction-defect-ledger.md), not a reconstruction of global Frobenius descent.

The maps commute with the previously studied quotients in the height variable: g_a divides g_b whenever a divides b. Thus vertical changes of height and horizontal doubling are compatible *on the same marked polynomial register*. Iterating the fiber product gives an exact recovery scheme at every dyadic cycle multiple, using the signed quotient at each successive length and its inherited parity agreement. No claim of a bijection on domino matchings is needed.

Integer replay: for m=2,...,16 and n=1,...,32, reduce the integer matrix whose j-th column is y^j g_n in the periodic m, antiperiodic m, and periodic 2m modules. Use row/column Euclidean operations, repeating a pivot if it fails to divide the remaining block. All 1,440 matrices give the predicted invariant factors; the marked fiber-product assertion comes from the coefficient-block proof, not the Smith counts alone.

## Matrix seam: even a two-register permutation hides an extra bit

The scalar fiber product above was also obtained independently in the [exact integral gluing card](https://github.com/eliottcassidy2000/abstract-structures/blob/f0577f8ba4e4559880f79691e74c9634bf13c0d0/abstract-concepts/signed-cycle-double-cover-exact-integral-gluing.md). The new distinction here is the extension class and what happens under the team's [matrix-monodromy generalization](https://github.com/eliottcassidy2000/math/blob/b504c8ebbb6256255a75c96dbcbd65adc13fdae9/research/fermat-koizumi-all-height-integral-monodromy-window-smith.md): scalar uniqueness does **not** persist for a seam which swaps two physical registers.

With seam T on V=Z^r, interpret “doubled” as length 2m with seam T², and the shorter reads as seams +T,−T at length m. Before the g_n relations, the halves (a,b) map to (a+Tb,a−Tb); because T is unimodular, this identifies the doubled register with the pairs agreeing mod 2. The map commutes with y, so the same snake-lemma obstruction applies after imposing g_n: the two shorter reads still describe every compatible pair, but they may no longer determine a unique lift. For any T this extra kernel is an F₂-vector space, and its exact presentation is ker(g_n on Q₀) modulo the reductions of the two signed kernels before imposing g_n.

For the plain swap T of e₁,e₂, T²=I and the doubled register is two copies of the positive length-2m module C. Unfolding the swap orbit, each shorter register is also C: starting with e₁ identifies e₂=y^m e₁ for +T and e₂=−y^m e₁ for −T. Thus the two readouts are
```
(x,y') ↦ (x+y^m y', x−y^m y').
```
Their common kernel is exactly the diagonal copy of C[2] (after the invertible position shift y^m in the second input). Since C has only one cyclic torsion slot, the doubled read is unique iff n/gcd(2m,n) is odd. Otherwise there are exactly two lifts for every compatible pair. For m=2, n=8, the nonzero hidden class is g₄(y)(e₁+e₂): each doubled component has order two, +T reads twice the same class, and −T cancels the class. This gives a concrete signed-permutation strip obstruction, not an arbitrary alteration of the height polynomial.
