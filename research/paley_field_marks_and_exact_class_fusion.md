# Four field marks and the exact class fusion of an unmarked projective Paley frame

Let q=p^r≡3 mod 4. The board is the switching class of the skew sign matrix on P¹(F_q) defined by the quadratic character of the determinant of two representative vectors. A Frobenius input is a projective permutation in G=PSL2(F_q), shown on that board. Marks are ordered, individually fixed vertices. Global tournament reversal is not permitted. The goal is to see G-conjugacy classes intrinsically, rather than through an externally named field coordinate system.

If r>1, **exactly four marks** are necessary and sufficient for full class recovery. Once three marks are sent to infinity, zero and one, a fourth works exactly when its coordinate generates F_q over F_p. With no marks, the board determines only field-automorphism orbits on G-classes. It determines exactly 8 packets at q=27, out of 16 classes; the six split order-13 classes become two packets and the nonsplit classes become three packets. Over a prime field there is no field fusion and no marks are needed for class recovery from the entire board and permutation.

## The automorphisms and the marking threshold

PSL2 and field Frobenius preserve the board up to vertex-sign switching. Conversely normalize an automorphism to fix infinity by PSL2 transitivity. Every outgoing sign from infinity is the same in the standard representatives, so any putative gauge signs are now all equal: the affine restriction preserves the quadratic character of x−y literally. The [Carlitz–McConnel theorem in Bruen–Levinger's Theorem 1](https://doi.org/10.4153/CJM-1973-113-4) gives x↦a+b x^(p^j) with b a square. Thus the full switching group is PSL2⋊Gal(F_q/F_p).

An arbitrary ordered triple can be put at infinity, zero, one by PGL2. Even if this normalization is not in PSL2, it normalizes the semidirect switching group: square determinant class is preserved by the field maps and conjugation by any fixed PGL2 element leaves the semilinear determinant square condition unchanged. The pointwise stabilizer of the standard triple is exactly Gal(F_q/F_p). If additional marks generate F_(p^d) after normalization, precisely Gal(F_q/F_(p^d)) survives. In particular a primitive field-generator mark makes the full labeled board rigid. There are Σ_(e|r) μ(r/e) p^e successful choices for the fourth mark when r>1.

If d<r, the surviving p^d-power map really moves an inner class: take a generator of the split torus of order m=(q−1)/2. It is conjugate to its p^d power in G only if p^d≡±1 modulo m, which is impossible since 1<p^d<m−1 for these odd extensions. Any set of at most three ordered marks can be extended to a triple, so cannot suffice. This also proves the exact requirement on the fourth coordinate, not merely that a generating mark is convenient. Once the marks kill the residual group, the named [quadratic class observer](projective_paley_quadratic_class_function_universality.md) can be transported intrinsically from the registered chart. This is a statement about all intrinsic observations of the whole permuted board, not a claim that a fixed short loop suffices.

## Exact number of visible class packets at every field stage

Normalize at least a triple and suppose the marked coordinates generate F_(p^d), where d|r. Put s=r/d. The number of packets is
```
(1/(2s)) Σ_(e|s) φ(s/e) (p^(de)+5).
```
For the unmarked board the same formula applies with d=1 because inner conjugation is already factored out. To prove it, for a field power p^j put c=gcd(r,j), allowing gcd(r,0)=r. Identity and both unipotent classes are unchanged. Nontrivial semisimple classes are nonzero torus exponents up to inversion, in cyclic groups of sizes m_−=(q−1)/2 and m_+=(q+1)/2. The number of fixed nonzero exponent-orbits in a torus of size m is
```
(gcd(m,p^j−1)+gcd(m,p^j+1))/2 − 1.
```
This follows by averaging the two fixed counts of p^j and its composition with inversion, then excluding zero. Because r and c are odd, the two gcd values for m_− are (p^c−1)/2 and 1. For m_+ they are (p^c+1)/2 and 2 in some order (j parity changes which is which). These follow from the Euclidean exponent gcd identities; the factor 2 is retained on the smaller nonsplit term because m_+ is even. Hence each field power fixes exactly (p^c+5)/2 inner classes. Averaging j=0,d,...,(s−1)d gives the formula.

At q=27 and d=1 it gives (32+2·8)/6=8 packets. The two cyclic torus terms contribute 2 and 3 respectively, with three more from identity and the two unipotent classes. This explains the exact intrinsic ceiling independently of which anchor-free loop sequence is tested. It does not alter or prove an arithmetic prime inequality.
