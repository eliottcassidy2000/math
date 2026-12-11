# Binary two-dimensional annihilators: the Fano remainder gives every capacity

Consider a multiset of two-dimensional vector subspaces of \(\mathbb F_2^r\), with each nonzero point covered at most \(\ell\) times. Repeated subspaces are allowed because distinct marked branches can use the same map. For every \(r\ge2,\ell\ge0\), the exact maximum is
\[
 C(r,\ell)=\left\lfloor\frac{\ell(2^r-1)}3\right\rfloor
              -\mathbf 1_{\{r\ {\rm odd},\ \ell\equiv1\pmod3\}} .
\]
This resolves the fractional cases of the [Singer-orbit incidence ladder](https://github.com/eliottcassidy2000/math/commit/6ab04be4c5ef2a07d4a6e7308e6e1c45a1f1d7e8) for binary lines. The single missing block is a hyperplane-parity effect, not an absence of sufficient point budget.

## Obstruction

Each line consumes three incidences, giving the floor. In the exceptional case attaining that floor would leave exactly one deficit point (with one uncovered incidence). Outside any hyperplane each projective line contributes zero or two incidences, and the total permitted incidence outside is \(\ell\,2^{r-1}\), which is even. Thus the deficit outside every hyperplane must be even. A hyperplane not containing the unique deficit point contradicts this. This is the binary-line instance of the hole-divisibility method in [Honold, Kiermaier and Kurz](https://arxiv.org/abs/1611.06328), applied to a multiset of deficits.

## Exact construction

For even \(r\), view \(\mathbb F_2^r\) as a space over \(\mathbb F_4\): the one-dimensional \(\mathbb F_4\)-spaces are disjoint binary lines partitioning all nonzero points. Repeat \(\ell\) times.

In odd rank, reduce recursively to the Fano plane. If \(W\subset V\) has even codimension two and \(\dim W=r-2\ge3\), write \(V=W\oplus U\) and identify \(W\) with \(\mathbb F_{2^{r-2}}\), and \(U\) with any two-dimensional subspace of that field. The graphs \((ax,x)\), \(x\in U\), for each field element \(a\), partition \(V\setminus W\): for every \(x\ne0\), multiplication by \(x\) is bijective. Use \(\ell\) copies of these graphs, leaving only the same packing problem inside \(W\). In rank three, let \(\ell=3a+b\), \(0\le b<3\). Use \(a\) full copies of the seven Fano lines. For \(b=0\) add none, for \(b=1\) add one line, and for \(b=2\) add the four lines complementary to the three through a marked point. These four cover every other point twice and miss the marked point. The resulting counts attain the asserted bound in all cases.

## Integral consequences

In the common-congruence order of depth \(c\), mark \(d\) binary branches of rank \(s\). A hidden residue rank \(r=s+2\) after any \(j\) omissions is possible iff \(d\le C(s+2,j-1)\). The reason is that the annihilator two-spaces in the dual must have trivial intersection in every set of \(j\), precisely the point capacity \(j-1\); the lifted branch maps give the free quotient of length \((s+2)c\). If \(d\) exceeds the bound then no mixed-exponent quotient can reach that length either.

For example, for binary rank-three branches and three omissions, the entire hidden-length ladder is
\[
\begin{array}{c|cccc}
 d&3\ldots10&11\ldots20&21\ldots30&31\text{ and up}\\
 \text{maximum length}&6c&5c&4c&3c .
\end{array}
\]
The top endpoint is the size-ten hyperoval over \(\mathbb F_8\) (a conic and its nucleus, reduced to binary blocks): quotient by one branch to see the two-branch bound, and lift the hyperoval for attainment. Next comes \(C(5,2)=20\); below that, one-dimensional annihilators allow \(2(2^4-1)=30\) branches. Rank three is always obtained by identical surjective branch maps. This finite gluing budget does not give a global section estimate.
