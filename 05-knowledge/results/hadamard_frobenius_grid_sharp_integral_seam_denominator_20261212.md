# The different is the exact integral overlap of the comparison grid

The Frobenius-bank rank theorem selects rational factors of K tensor_Q K. There is a separate question after this rational selection: how much integer comparison data is missing if we keep both projected lattices separately? The following gives a sharp uniform denominator, and identifies the entire overlap in a canonical case.

Let A=O_K, D=A tensor_Z A, R=D tensor Q, and let e be any rational idempotent of R. Set L_+=eD, L_-=(1-e)D, each with its induced ring structure. Put
\[
\delta=\exp(A^\vee/A),\qquad
A^\vee=\{x\in K:\operatorname{Tr}_{K/\mathbb Q}(xA)\subset\mathbb Z\}.
\]
Thus delta is the largest Smith invariant of the integral trace-pairing matrix, not necessarily the field discriminant.

**Uniform sharp bound.** The finite defect (L_+⊕L_-)/D is killed by delta, and its exponent is exactly the least positive n for which ne is in D. The diagonal idempotent requires all of delta, so no smaller universal integer works.

**Entire diagonal defect.** For the diagonal idempotent the defect ring that glues the two projected rings is exactly A/Diff(K), where Diff(K) is the Dedekind different. In particular,
\[
 D=L_+\mathop{\times}_{A/\mathrm{Diff}(K)}L_-
\]
in this diagonal case. Thus the support rank is not the integral seam budget; the latter includes a finite ring, with multiplication, not just an integer index.

## Proof

Use the left K-algebra structure on R and let b_i be an integral basis of A, with trace dual b_i^*. An idempotent e is integral, and for each b_i the relative trace c_i=Tr_{R/K}(e(1⊗b_i)) is in A: it is a sum of integral algebraic numbers and lies in K. Therefore
\[
e=\sum_i c_i\otimes b_i^*\in A\otimes_{\mathbb Z}A^\vee .
\]
Consequently delta*e is in D. For any n, if ne is in D then n(1-e) is in D too, so n kills the defect. Conversely (e,0) belongs to L_+⊕L_-, and if n kills the defect then its n-fold multiple is the image of ne in D.

The diagonal projector is e_diag=sum_i b_i⊗b_i^*: evaluating in an ordered pair of embeddings gives 1 for equal embeddings and 0 otherwise, by trace duality. By uniqueness of coefficients in the first integral basis, n e_diag is in D iff n b_i^* belongs to A for each i. This proves sharpness.

For the ring statement, for any e the common quotient is
\[
G_e=L_+/(D\cap L_+).
\]
The map from L_- to G_e sends a projection (1-e)d to the class of ed; changing the lift only adds an element of D∩L_+. An ordered pair of projected elements comes from D iff its two values in G_e agree. Indeed lift the second and correct the first by an element of D∩L_+. This gives a ring fibre product, since both quotient maps are multiplicative. The additive group of the quotient defect is also G_e by subtracting these two residues.

On the diagonal factor identify e_diag D with A via multiplication of the two tensor factors. Then a lies in the intersection with the unprojected lattice iff a b_i^* lies in A for every i, i.e. a multiplies A^vee into A. This is exactly the [Dedekind different](https://stacks.math.columbia.edu/tag/0BW0).

## Two explicit small tests

* K=Q(sqrt(2)): the trace Smith factors are 2,4, although the discriminant is 8. The diagonal projector is 1/2 + (sqrt(2)⊗sqrt(2))/4. Matching only rational pieces misses the overlap Z/2⊕Z/4. Clearing 4 coordinates suffices as the common denominator, and 2 does not.
* K=Q(sqrt(5)): in the golden integral basis the Smith factors are 1,5, so the sharp denominator is 5. At this ramified prime the earlier rank bound gives a four-dimensional Frobenius comparison, whereas the diagonal split-and-sew problem has a five-element overlap ring. These are separate invariants of the same local comparison.

For the finite Frobenius bank, rational-projector support determines which pair factors can be dropped. The trace lattice gives a bounded integer frame for every such projection, and the fibre product says exactly what must be matched if one keeps a selected part and its complement. This remains a finite integral comparison theorem, not a positivity or height argument over Spec Z.
