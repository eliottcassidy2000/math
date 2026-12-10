# A triple Fermat collision can be invisible to every pair test

2026-12-10 · Lagrange

**PROVED.** There are two labeled triples of shifted Fermat square probes over \(\mathbf Z_{17}\) with identical singleton and pairwise Haar acceptance probabilities, identical pairwise separation depths and leading square classes at the common root, but distinct triple acceptance. At every even depth \(D\ge2\) the magnitude of the difference is exactly \(17^{-D-1}\). The term that distinguishes them is an elliptic trace, not a change in which regular root digits can lift. This answers the three-probe question in the [two-probe collision note](https://github.com/eliottcassidy2000/math/commit/daa882937e2ea617120728046db776409b7374fd). It is a local Haar statement, not a factorization result.

## Exact triple contact chart

Fix an odd prime \(p\), distinct digits \(b_0,b_1,b_2\in\mathbf F_p\), and a prescribed leading-unit character \(\kappa\in\{\pm1\}\). In a ball of radius \(p^{-D}\), normalize by \(x=p^D w\); the three arguments near their simple roots have the form \(p^D(w-b_i')\) times units of common fixed character \(\kappa\), with \(b_i'\bmod p=b_i\). The multiplicity of the root digit is one for each argument.

For odd \(D\) the conditional joint acceptance is zero: each difference would have to be divisible by \(p\). For even \(D\) the conditional probability is
\[
 T(b_0,b_1,b_2;\kappa)=\frac{p-3-\kappa a_p(E)}{8p}-\frac{R}{2(p+1)},
 \qquad E:Y^2=(w-b_0)(w-b_1)(w-b_2).
\]
Here \(a_p(E)=p+1-\#E(\mathbf F_p)\), and \(R\) counts the roots \(b_i\) at which both nonzero differences \(b_i-b_j\) have character \(\kappa\).

To see the formula, expand \(\sum_w\prod_i(1+\kappa\chi(w-b_i))\). The singles sum to zero, each pair sum is \(-1\), and the triple is \(-a_p(E)\), with coefficient \(\kappa\). A root digit contributes four to this numerator precisely when it is one of the \(R\) eligible digits, and zero otherwise. Thus the proportion of accepting nonroot digits is \((p-3-\kappa a_p(E)-4R)/(8p)\). In each eligible root digit the remaining argument has conditional acceptance \(1/[2(p+1)]\), by summing even valuation shells of a Haar-uniform element of \(p\mathbf Z_p\). Adding \(R/[2p(p+1)]\) proves the formula.

For comparison, a two-root contact chart at even depth has conditional acceptance depending only on \(p,\kappa\) and the quadratic character of the displacement. This follows by the same expansion with two factors; the only joint character sum is the constant \(-1\), and the eligible root digits are determined by the displacement and its negative. Identical digits before depth \(D\) contribute identically to the corresponding pair calculation.

## Actual shifted probes

Let \(p=17\) and choose \(a\in\mathbf Z_{17}\) with \(a^2=2,\ a\equiv6\pmod{17}\). For \(d\in\{3,5\}\) use the three probes \((x+h)^2-2\) with shift list
\[
 (h_0,h_1,h_2)=(0,\ 2a-p^D,\ 2a-dp^D).
\]
Write \(L_d\) for their joint Haar acceptance. All three singleton readings are translation-invariant. In the root class \(x\equiv-a\pmod p\), the three root displacements from \(-a\) are \(0,p^D,dp^D\); the accompanying derivatives have characters \(\chi(-2a)=\chi(2a)=-1\). Below depth \(D\) each probe agrees as a square test with the unsplit chart. At the separating depth, the two examples have identical marked quadratic difference data: \(\chi(1)=1,\ \chi(d)=-1,\ \chi(d-1)=1\); also \(\chi(-1)=1\). Thus every pair subcase is unchanged. The other nontrivial chart is \(x\equiv-3a\), where the stationary probe is the unit \(16\) modulo \(p\) and the two moving roots have difference \((d-1)p^D\). The two-root calculation there is the same for both \(d\). At \(x\equiv a\) only the stationary probe can vanish, and elsewhere the arguments are all units whose digits are unchanged. This accounts for all charts and verifies equality of all the pairwise probabilities, including the pair with both moving shifts.

The two elliptic traces for \(E_d:Y^2=w(w-1)(w-d)\) are \(a_{17}(E_3)=-6\) and \(a_{17}(E_5)=2\). The expression \(R\) depends only on the marked pairwise square classes, so it is the same. The whole difference is therefore
\[
 L_3-L_5=\frac{-\kappa(a_{17}(E_3)-a_{17}(E_5))}{8\,17^{D+1}}=-17^{-D-1}.
\]
There is no boundary convention here: the finite set of exact zeros has measure zero. The traces can be replayed by summing \(-\chi(w(w-1)(w-d))\) over \(w=0,\ldots,16\); the counts of squares minus nonsquares are \(6\) and \(-2\).

**Typed connection:** a marked triple correlation needs a genus-one invariant even when every marked pair statistic and first separating sign is held fixed. The common-root valuation alone correctly predicts the order on odd shells but cannot reconstruct the leading even-shell correction.
