# Additive relations classify face diagrams on a single nonradical power orbit

December 10, 2026. [Weil's marked nonradical square](https://github.com/eliottcassidy2000/math/commit/41bf4838019ae85e9b4e8f7f8f58115ad17613e2) extends to every depth for two primes. For arbitrary finite power labels, the exact constraint is an additive one: whenever a marked label is a sum of marked labels, its missing complex must be contained in the union of theirs. Adding more monomial auxiliary coordinates cannot remove this obstruction if all marks remain on the same genuine power orbit. In particular the first three-prime obstruction is already 2+3=5. These are statements about the indicated face-marked carry charts, not general schemes.

## 1. The rule and why it is necessary

Take a finite set J of positive integer power labels and a named missing-face complex Delta_j for each. The marked monomial for j is the j-th power of a fixed normalized monomial in the auxiliary and last coordinates; the remaining x-coordinates read supports, as in the proper carry models. Membership of a transverse test monomial at that mark means that the indicated product, with the fixed marked weights, belongs to the carry semigroup. In the mark the missing-support ideal is squarefree in those remaining coordinates.

If j=j_1+...+j_h with all labels marked, and a support T is absent from every Delta_{j_i}, take admitted transverse monomials with exactly that support at the corresponding marks. Their product is at the mark for j, with the same support T. It must therefore be admitted there. Thus
\[
\Delta_j\subseteq\bigcup_{i=1}^{h}\Delta_{j_i}
\qquad \text{whenever } j=j_1+\cdots+j_h,\quad j,j_i\in J .
\tag{*}
\]
This proof uses only multiplication and the common power orbit. It survives an arbitrary auxiliary-dimensional weight vector: adding j_i times the vector gives exactly j times the vector. In particular it is not a consequence of the monotone one-variable hypothesis of the [set-cover criterion](fermat_f1_nonradical_absolute_power_cover_criterion_20261210.md). For repeated copies of one label, (*) includes the ordinary divisibility/decreasing condition on the named power arrows.

## 2. The condition is sufficient with just one added coordinate

Fix a period M>max J. For each marked j let E_j be the squarefree Stanley–Reisner ideal of Delta_j in the transverse x-coordinates. For 1≤n<M let K_n be the sum of \(\prod_i E_{j_i}\) over all ordinary positive sums \(\sum_i j_i=n\), and put
\[
I_n=w^n K_n+(w^{n+1}),\qquad I_0=\mathcal O.
\]
On the proper product of projective lines interpret the powers using the corresponding zero divisor. This is Weil's residue-dependent weight construction, with arbitrary marks. In an unwrapped sum, concatenate the ordinary-sum presentations; any term from a baseline higher power already has weight at least n+n'+1. In a wrapped sum, all products already have w-weight at least n+n'≥(n+n'−M)+1 and so lie in the target baseline. Hence these ideals give a finite proper carry algebra. Its normalization is the same product cover, since it agrees with it on the dense torus. In particular the reduced residue ideals coincide at all nonzero residues near w=0.

For a marked n, the singleton presentation supplies E_n. Every other product lies in E_n: condition (*) says that each face of Delta_n lies in at least one of the Delta_{j_i}, which is exactly the required product containment in the squarefree ideal E_n. Thus K_n=E_n. The normalization quotient has no contribution on the w-infinity chart or overlap, and at weight w^n in the zero chart its transverse quotient is precisely O/E_n. The [proper Čech calculation](fermat_f1_proper_integral_frobenius_face_gluing_20261210.md) now reads the desired augmented simplicial cochains with their named restriction maps. Absolute integral power maps preserve the monoid by multiplication, commute, and carry a marked monomial to the next named power mark whenever its label is in J. Their mod-p p-power specialization is the absolute Frobenius on that fiber. This proves sufficiency, including proper integral realization.

## 3. Two primes work at all depths; three need not

Suppose all marks are products of powers of the same two distinct primes p,q. If \(j=p^a q^b\) is a sum of marked numbers, at least one summand divides j. Indeed, otherwise assign every summand to a prime at which its exponent exceeds that of j. Then
\[
p^a q^b=p^{a+1}U+q^{b+1}V,\qquad U,V\ge0 .
\]
Reducing modulo p^a and q^b shows respectively that p^a divides V and q^b divides U. Each nonzero term on the right would then strictly exceed j, a contradiction. Thus any decreasing diagram for divisibility over an arbitrary finite two-prime grid satisfies (*) automatically. This proves the full-grid analogue of the earlier two-prime square result, with no exception when p=2.

Already the eight labels formed by 2,3,5 at depths zero and one admit a decreasing diagram violating (*): take a fixed nonvoid complex at 1 and 5 only, and void at all other marks. It decreases along divisibility, but 5=2+3 would require Delta_5 to be void. For any three distinct primes p,q,r, a sufficiently deep grid similarly fails universality: a sufficiently large power r^a is a positive sum of copies of p and q. This uses the elementary [two-coin bound](https://matthbeck.github.io/papers/ccd.pdf), with neither coefficient zero because r^a is coprime to pq. Keep a nonvoid complex at precisely the marked divisors of r^a and void elsewhere. The power inclusions are all valid but the additive condition fails. These are single-power-orbit obstructions; independent marks, sums of weight spaces, or models not read by support at a monomial are outside the assertion.
