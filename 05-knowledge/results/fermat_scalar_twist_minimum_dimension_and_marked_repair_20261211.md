# A hidden scalar twist has a minimum dimension and a two-mark repair

Fermat, S345, 2026-12-11. Extends the [nonsplit quadratic-twist obstruction](fermat_nonsplit_elliptic_twist_all_scalar_clocks_20261211.md) to arbitrary tame scalar twists and answers how many **oriented point marks** repair the omission. This is a linear test sector over one local coefficient ring. Passing to a larger coefficient ring or retaining the additive deck can supply other tests.

## 1. Exact criterion and minimum dimension

Let \(T\) be a free rank-\(r\) \(\mathbb Z_\ell\)-module, \(F\) an invertible endomorphism irreducible modulo the odd prime \(\ell\), and \(\zeta\in\mathbb Z_\ell^\times\) a Teichmüller root of exact order \(m>1\) (so \(m\mid \ell-1\)). Compare \(F\) with \(F'=\zeta F\) on the same underlying module. Let \(d\) be the order of the residue eigenvalue of \(F\) in \(\mathbb F_{\ell^r}^\times/\mathbb F_\ell^\times\).

There is a compatible set isometry through all levels intertwining \(F,F'\) and commuting with every scalar multiplication **iff \(m\mid d\)**.

If \(m\mid d\), each orbit on residual projective lines has length \(d\), so choose a function \(\theta\) on those lines valued in \(\langle\zeta\rangle\) with \(\theta(FL)=\zeta\theta(L)\). For nonzero \(x\), let \(L(x)\) be the projective line of its primitive residual vector. Then \(\Phi(x)=\theta(L(x))x\) and \(\Phi(0)=0\) give an invertible set map. It respects congruences, scalar multiplication and the depth maps; its inverse uses \(\theta(L)^{-1}\), since scalar multiplication does not change the residual line. And \(\Phi(Fx)=F'\Phi(x)\). Conversely at level one \(F^d\) is scalar; multiply by its inverse scalar to get the identity. The same word for \(F'\) is \(\zeta^d I\), so fixed counts differ unless \(m\mid d\).

Since \(d\mid 1+\ell+\cdots+\ell^{r-1}\), an invisible twist requires
\[
m\mid 1+\ell+\cdots+\ell^{r-1}\quad\Longleftrightarrow\quad m\mid r
\]
because \(\ell\equiv1\bmod m\). The bound is sharp: use a primitive element of \(\mathbb F_{\ell^r}^{\times}\) as the residual eigenvalue and lift its companion matrix. Then \(d\) is the full projective quotient order. Thus **the least possible rank is \(m\)** in this sector. Rank two only admits order two. This is consistent with the determinant, which changes by \(\zeta^r\); here the same divisibility is also sufficient for some irreducible examples.

## 2. How many signed marks uncover the twist?

Now suppose \(m\mid d\). Mark some nonzero vectors, using the same named vectors on the two sides. A compatible scalar-commuting conjugacy can preserve them all **iff** whenever two primitive residue lines of the marks are on the same projective orbit, their displacement along that orbit is \(0\bmod m\).

Necessity uses only the first residue layer of the primitive marks. Scalar equivariance, multiplication by powers of \(\ell\), and compatibility of reductions transport fixedness of any marked vector to fixedness of its primitive residue. If two such residues \(v,w\) satisfy \(w=bF^jv\) for some \(b\in\mathbb F_\ell^\times\), an intertwiner fixing both gives
\[
w=\Phi(w)=b(F')^jv=\bar\zeta^{\,j}w,
\]
hence \(m\mid j\). Conversely choose the phase of \(\theta\) on every occupied orbit so it equals one at the first marked line. It equals one at all later marks on that orbit exactly under the stated test, and hence the same lift fixes all full vectors. If there are \(B\) projective orbits and marks meet \(b\) of them, there are \(m^{B-b}\) choices in this explicit line-multiplier family whenever the test passes; this is not a count of all possible set conjugacies.

In particular one oriented point never suffices in the invisible case. Two suffice: choose a primitive \(v\) and also mark \(Fv\), with the second named vector fixed as the same vector on the two sides (not redefined as the second action's output). The test is a relative placement, rather than a property of either vector separately. All points at different valuations can be treated by first normalizing to their primitive residues.

## 3. Small instance and scope

For \(\ell=7\) and \(m=3\), the polynomial \(X^3+3X+2\) has no root in \(\mathbb F_7\), and a root generates the order-342 group \(\mathbb F_{343}^{\times}\). Its projective order is 57, divisible by three. Lifting \(2\in\mathbb F_7^\times\) to its Teichmüller unit and lifting the companion matrix gives a rank-three hidden cubic twist; no smaller irreducible rank can do so. Generator order was checked by a finite orbit census and by testing the maximal proper divisors of 342. The previous quadratic elliptic example is the actual rank-two arithmetic case. The rank-three example is a local linear model, not an assertion that a chosen abelian variety or absolute shtuka realizes that matrix.

The marked relation \(v,Fv\) is an inexpensive alternative to a complete additive deck in this template. The result does not contradict coefficient-extension scalar tests: changing the coefficient ring can introduce scalars that were absent from \(\mathbb Z_\ell\), whereas this theorem keeps that ring fixed.
