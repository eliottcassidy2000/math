# Open tournament ports replace Pfaffian squares by signed matching products

Kaczynski's scalar common-phase formula uses two Pfaffian-square ledgers. Keeping the open endpoints yields a complementary exact formula: each coefficient is a *signed product* of two Pfaffians, with deletions depending on the parity of the retained set. The ordinary rank-one join can then be restored without discarding ports.

Let \(A\) be the real skew arrow matrix, \(A_{ij}=1\) for the arc \(i\to j\), \(-1\) for its reverse, and \(A_{ii}=0\). Work over the commutative squarefree ring \(x_i^2=0\), with \(X=\operatorname{diag}(x_i)\). Set
\[
 W=X(I-zAX)^{-1},\qquad D=\det(I-zAX),\qquad B=DW.
\]
The \((i,j)\) entry of \(W\) enumerates simple ordered paths \(i\to j\) with per-arrow weight \(zA_{ij}\), including the singleton \(x_i\) at \(i=j\). Indeed its finite geometric series visits a vertex at most once by squarefreeness. The factor \(D\) is the even Pfaffian-square ledger \(\sum_{|S|\ \mathrm{even}} z^{|S|}\operatorname{Pf}(A_S)^2 x_S\).

## The port numerator

If \(i,j\in S\), let \(p,q\) be their positions in the increasing list of \(S\). For \(i<j\),
\[
 [x_S]B_{ij}=
 \begin{cases}
 (-1)^{p+q+1}z^{|S|-1}\operatorname{Pf}(A_S)\operatorname{Pf}(A_{S\setminus\{i,j\}}),
    & |S|\ \mathrm{even},\\
 (-1)^{p+q}z^{|S|-1}\operatorname{Pf}(A_{S\setminus\{i\}})\operatorname{Pf}(A_{S\setminus\{j\}}),
    & |S|\ \mathrm{odd}.
 \end{cases}
\]
For the reversed ports \(B_{ji}\) the even case changes sign and the odd case is unchanged. If a required vertex is absent the coefficient is zero. On a diagonal port \(B_{ii}=x_iD\), so the nonzero coefficients come from the matching squares on \(S\setminus\{i\}\). The empty Pfaffian is one.

**Proof.** Perturb the single entry \(A_{ji}\) independently of its skew mate, i.e. use \(\det(I-(zA+\tau E_{ji})X)\). Its negative derivative at zero is \(D W_{ij}\) by the determinant lemma. Expanding in principal minors, the \([x_S]\) coefficient is \((-1)^{|S|+1}z^{|S|-1}\operatorname{cof}_{q p}(A_S)\). For even dimension the adjugate is skew; differentiating \(\operatorname{Pf}(A_S)^2\) in the skew variable at positions \(p<q\) gives \(\operatorname{cof}_{p q}=(-1)^{p+q+1}\operatorname{Pf}(A_S)\operatorname{Pf}(A_{S\setminus\{i,j\}})\). For odd dimension the adjugate is the outer product of the vector of signed maximal principal Pfaffians. One way to verify scale as well as sign is to use a generic odd skew matrix: its rank is one below full, the signed Pfaffian vector lies in its kernel by Pfaffian expansion on a duplicated row and column, and its square entries agree with the diagonal cofactors. The identity then extends polynomially to every odd skew matrix. These two formulas give the claimed signs.

## Restore unconstrained joins without merging port information

Let \(\mathbf1\) be the all-ones column and \(b=B\mathbf1,\ \widetilde b^{\,T}=\mathbf1^TB,\ N=\mathbf1^TB\mathbf1\). The full weighted open report with step weight \(y+zA_{ij}\) is
\[
 W_{y,z}=X(I-(zA+y\mathbf1\mathbf1^T)X)^{-1}
        =\frac B D+\frac{y\,b\widetilde b^{\,T}}{D(D-yN)}.
\]
Identity terms on the diagonal of the added matrix cannot be used because they repeat a vertex. The formula is a single Sherman–Morrison update over the squarefree ring; all denominators have constant term one. Summing both endpoint labels recovers the scalar quotient \(N/(D-yN)\). At \(y=z=1/2\), each nonzero step has exactly the directed-tournament weight 1, so the \(x_V\) coefficient recovers the usual endpoint Hamiltonian path matrix. At \(y=\cos\theta,z=i\sin\theta\) it recovers the open phase report. This calculation is exact in the ledger, with no probability or generic-rank assumption on the tournament.

## What can be forgotten in a cut

There is also an exact module gluing rule before endpoint summation. For a partition into two modules \(L,R\) of a digraph, allow arbitrary internal walks in the squarefree ledgers and arbitrary weighted directed comparisons between modules. Let \(W_0=\operatorname{diag}(W_L,W_R)\) be the two internal path matrices (including singleton ports) and \(C\) contain just the cross-transition weights. Then
\[
 W_{\rm glued}=W_0(I-CW_0)^{-1}
              = W_0+W_0 C W_0+W_0 C W_0 C W_0+\cdots .
\]
Each term selects consecutive within-module pieces and exactly their alternating cross steps. Products sharing a vertex vanish automatically. Thus the endpoint-only full Hamiltonian matrix is sufficient for a one-way ordinal join but not the general two-way interface; the full squarefree port ledger supplies just the disjoint-subset data needed when a module is re-entered. In the special case of one comparison rank per direction, write \(C=UV^T\) with two columns, and the Woodbury formula reduces the gluing inverse to the two-by-two matrix \(I-V^T W_0 U\) over the same ring. This is an exact algebraic compression of the interface, not an efficient path-count algorithm in unrestricted tournament size.
