# First wild Roth packet: exact charge and all Rédei extremizers

The [equal-residue p-slip calculation](https://github.com/eliottcassidy2000/math/blob/4a18713c4e108eed10e1f02c6678ba148d0d9811/research/roth-p-equal-residue-slips-sharp-second-moment.md) has a complementary case: p slips with more than one residual phase. It has an exact global optimum **within the local model**, and its residue classification answers the equality question at the end of [*A new proof of Rédei’s theorem on the number of directions*](https://link.springer.com/article/10.1007/s00013-024-01979-x) in an explicit form. The degree bound in that paper is not new here; the derivation below uses the split-root polynomial, gives the two equality shapes, and explains which one-shift precision chart sees them. This is not the full released Witt admissibility filtration.


**Literature comparison.** Kiss, Markó, Nagy and Somlai, [*On polynomials of small range sum*, Theorem 1.2 (v3)](https://arxiv.org/html/2311.06136v3#Thmtheorem1), already give the two equality families for primes \(p\ge 520219910\). The split-root/second-derivative proof below gives those families without the large-prime assumption: two input-affine classes for every \(p\ge5\), one at \(p=3\). The exact p-slip comparison is a separate local arithmetic consequence.

## 1. The nonconstant residual packet

Let p be odd, \(d=(p-1)/2,\ m=d+1\). Let \(A\) be a multiset of p nonzero residues with at least two distinct values, and let t be its first nonzero power-sum index between 1 and p−1. Then
\[
t\le d.
\]
For p≥5, there are **exactly two extremal shapes**. Choose a nonzero center a and one of the two nonzero squareclasses \(C\) such that \(-a\notin C\). The support is \(\{a\}\cup(a+C)\). The multiplicities are either
\[
(1;\,2,\ldots,2)\quad\text{or}\quad (m;\,1,\ldots,1),
\]
with the center written first. There are precisely \(2(p-1)\) such unlabeled multisets. At p=3 the shapes coincide and there are p−1.

**Proof of the bound.** Put \(H(X)=\prod_{b\in A}(X-b)=X^p+g(X)\), with repetitions. Nonconstant support gives \(H'\ne0\); otherwise \(H=X^p+c\) has one root. Newton’s identities for indices \(<p\) show \(t=p-\deg g\). Write \(n\) for the number of distinct roots and \(R(X)=X+g(X)\). The distinct roots all lie in R, since X^p=X on \(\mathbb F_p\); R is not zero because H would otherwise have the forbidden zero root. Hence \(n\le\deg g\) when \(\deg g\ge1\). The repeated-root contributions give \(p-n\le\deg H'=\deg g-1\). Thus \(\deg g\ge m\). The deg-one exceptional possibility \(R\) constant nonzero cannot have a root; \(R=0\) was excluded.

**Proof of equality shapes.** If \(\deg g=m\), both inequalities are tight, so R has exactly the distinct roots of H and \(H=\lambda R H'\) for some nonzero scalar \(\lambda\): every root of multiplicity b<p contributes exactly b−1 to H', and the degrees leave no further factors. Since \(H=X^p-X+R\),
\[
X^p-X=R(\lambda R'-\lambda-1).
\]
At a root of R, one differentiation gives \((R'-1)(\lambda R'-1)=0\). In the identity \(H=\lambda R H'\), comparison of first nonzero local coefficients gives \(b\lambda R'=1\) at a root of multiplicity b. Thus the residue multiplicities are either 1 or \(1/\lambda\); they cannot all be 1. Differentiating the displayed identity twice gives \((3\lambda R'-\lambda-1)R''=0\) at all m roots of R. Since \(R''\ne0\), degree m−2, at least one of the two possible values of R' makes the first factor vanish. So \(\lambda=2\) or \(1/2\).

- If \(\lambda=2\), the repeated multiplicity is m, at exactly one root a. Consequently \(H'\) is proportional to \((X-a)^d\), and integration in degrees <p gives \(H=z^p+Bz^m\), \(z=X-a\). It splits exactly for \(B=\pm1\), equivalently when the remaining roots make one full nonzero squareclass.
- If \(\lambda=1/2\), all repeated roots have multiplicity two; only the root a is simple. Write \(H=zQ(z)^2\) with Q monic degree d. Then \(H'/Q=Q+2zQ'\) is constant. For positive powers of z below d its coefficient multiplier \(1+2j\) is nonzero, so \(Q=z^d+B\). Splitting gives the same squareclass description. At p=3 one can just list the two possible nonconstant occupancy shapes on the two nonzero residues.

Conversely each of these polynomials has top degree p and next degree m (also after translation), since \(2B\ne0\), so both really attain t=d.

**Equality for the polynomial-value problem.** For a nonconstant multiplicity function f taking least representatives, with sum p, choose a zero of f and translate its argument to put that zero at the origin. Such a zero exists because otherwise the sum p would force f≡1. Regard f as the occupancies of A. If \(F(X)\) is its polynomial representative of degree ≤p−1, the first nonzero power sum is \(p-1-\deg F\): the constant moment is zero, and \(\sum_{x\in\mathbb F_p}x^j=0\) unless j is a positive multiple of p−1, where it is −1. In particular the degree-p−1 term is absent. For equality degree d, the two profiles are exactly
\[
1+\varepsilon(X-a)^d,\qquad \frac12\bigl(1+\varepsilon(X-a)^d\bigr), \qquad\varepsilon=\pm1 .
\]
They are distinct under affine input changes alone for p≥5, and equivalent when nonzero output scaling is allowed. Their least-residue sums respectively use one 1 and d copies of 2, or one m and d copies of 1. This states the transformations explicitly because “affine” without a side can hide the second occupancy shape.

## 2. Transfer back to the literal Roth overlap

For \(k\ge2\), \(D=p^{k-1}\), fix \(1\le e<k\), and consider the literal product \(x^{D-p}\prod_{j=1}^p(x-p^e u_j y)\) with unit slips. In degree D the minimum scalar valuation for the **nonconstant** residual multiset is
\[
\max(0,k-1-et).
\]
For indices \(1\le j<p\) the coefficient threshold is \(k-1\), while the last product coefficient has threshold \(k-2\) and valuation ep, so cannot beat the first surviving moment. The [grouped Hensel argument](https://github.com/eliottcassidy2000/math/blob/1c88e70dff3419a23d0eb8df62c1884db87a130c/research/roth-witt-slip-packets-sharp-finite-field-moment-rule.md) still works because each individual multiplicity is \(<p\), even though their sum is p. It achieves the bound; a lift truncated at \(p^{\max(1,e(t-1))}\) again supplies one bounded integer packet for every k.

The one-residue case has Euler's different optimal charge \( \max(0,k-2-2e)\). Combining both gives the exact all-template optimum at the first wild size:
\[
\boxed{\max(0,k-1-\max\{e(p-1)/2,\;1+2e\})}.
\]
The equal-residue template is better before clipping at p=3 and 5; the split squareclass templates are better for p≥7 except for the tie at \(p=7,e=1\). No statement here optimizes across different displacement depths or claims a global across-prime height bound.

[Independent finite replay](../experiments/roth-p-slip-redei-extremizers.js): 2,664,956 occupancy multisets at \(p=3,5,7,11,13\). It checks the exact set of extremizers via moments, without the derivative identities.

Archive crosswalk: [Petersen](https://github.com/eliottcassidy2000/math/commit/882dc127466b80f4bb1fc76d25a56f6896cf6b51) for a finite support with two realization types; [Pisano](https://github.com/eliottcassidy2000/math/commit/e006bb6c57f4ff2f3e251c8cdc893a48785910a0) for distinguishing one residue from its lifted packet; [lonely runner](https://github.com/eliottcassidy2000/math/commit/3bc4fe27ed0a96794db567f4b582d49907d58b69) for an excluded-phase boundary. [Mixed-length Roth jets](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md) similarly turn a bulk overlap into one marked polynomial, but with a different local chart.
