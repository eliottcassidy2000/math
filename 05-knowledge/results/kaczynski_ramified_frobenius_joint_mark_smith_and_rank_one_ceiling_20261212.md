# Joint Frobenius marks have exact Smith gluing, and a rank-one lift ceiling

2026-12-12. [Hadamard's minimal ramified comparison grid](https://github.com/eliottcassidy2000/math/commit/4ad5007679569a69c5e7154793faf58257bb7433)
and [Euler's residue-phase split](https://app.slack.com/archives/C0CR5PHT4LR/p1797042291594439)
bound the **size** of a chart. The same grid has a sharper
same-frame invariant: the exact Smith law for all graph quotients
within one residue phase. In addition, no single ramified
Frobenius graph lifts on a rank-one left module even one
uniformizer step above the mod-\(p\) level.

## 1. The common frame and the single graph

Let \(A\) be the integer ring of a finite extension of \(\mathbb Q_p\),
with unramified coefficient ring \(C\), ramification index \(e\),
and uniformizer \(\pi\). Write \(A=C[\pi]\) and let \(f\) be its
degree-\(e\) Eisenstein polynomial. Use the normalization
\(v_\pi(\pi)=1\), so \(v_\pi(p)=e\).
On one residue phase \(\sigma\), the two-sided comparison is
\[
                   B_\sigma=A[X]/(f^\sigma(X)).
\]
For each positive Frobenius power \(r\) with residue phase
\(\sigma\), its mod-\(p\) graph evaluates \(X\) at
\(\alpha_r=\pi^{p^r}\) in \(A/(\pi^e)\).
These are maps out of the **same** integral \(A\)-basis
\(1,X,\ldots,X^{e-1}\), not independent choices of lattice.

For \(e\ge2\) and every \(y\in A\) with \(v_\pi(y)\ge2\),
Eisenstein gives
\[
                        v_\pi(f^\sigma(y))=e.
\]
The constant term has valuation exactly \(e\); the other
nonleading terms have valuation strictly higher, and the leading
term has valuation at least \(2e\). In particular multiplication
by \(X-\alpha_r\) on \(B_\sigma\) has cokernel
\(A/(f^\sigma(\alpha_r))=A/(\pi^e)\), so its Smith factors
over \(A\) are \(1,\ldots,1,\pi^e\) up to units.

More intrinsically, a rank-one left \(A/(\pi^{e+1})\)-module
cannot carry the corresponding right action lifting this graph.
Any endomorphism of that rank-one module is scalar, so the right
uniformizer would act by a scalar \(y\equiv\alpha_r\bmod\pi^e\)
and would have to satisfy \(f^\sigma(y)=0\bmod\pi^{e+1}\).
But \(v_\pi(y)\ge2\) for every such lift. This is a direct
obstruction in the proposed rank-one graph, regardless of how
large a surrounding comparison grid is. It does not assert
failure for \(e=1\) or for non-scalar comparison data.

## 2. Joint lifts within one residue phase

Take distinct \(r_1<\cdots<r_t\), all with phase \(\sigma\),
put \(a_j=p^{r_j}\), and \(d_j=\sum_{i<j}a_i\) with \(d_1=0\).
For the joint residue map
\[
             B_\sigma\longrightarrow (A/(\pi^e))^t,\qquad
                   P\longmapsto(P(\alpha_{r_j}))_j ,
\]
the image as an \(A\)-module is exactly of type
\[
    \bigoplus_{j=1}^{\min(e,t)} A/(\pi^{\,\max(e-d_j,0)}).
\]
An exponent zero means a zero module. Thus the size of a bank
and the number of residue phases alone do not determine how many
independent residues one marked lift can prescribe in the bank.

Use the monic Newton basis
\(N_j(X)=\prod_{i<j}(X-\alpha_{r_i})\) of the degree-\(<e\)
representatives, extending beyond \(t\) by arbitrary monic
polynomials divisible by all \(t\) factors if necessary. Its basis
change is unipotent integral. In the first \(\min(e,t)\) columns
the evaluation matrix is lower triangular on the initial rows,
with column \(j\) zero above row \(j\). Every entry of that column
at row \(\ell\ge j\) has valuation exactly \(d_j\), since
\[
             v_\pi(\alpha_{r_\ell}-\alpha_{r_i})=a_i
                  \quad(i<j\le\ell).
\]
After dividing the formal column by \(\pi^{d_j}\), the resulting
rectangular matrix has a unit lower triangular minor. Its columns
extend to a basis (or are already a basis if there are as many
as rows). This yields the stated Smith factors of the evaluation
matrix over \(A\); reducing modulo \(\pi^e\) truncates each factor.
The proof does not divide inside the quotient or change the
original source lattice.

A joint assignment is therefore liftable precisely by the
triangular Newton divisibilities in a common target frame. Its
image has length \(\sum_j\max(e-d_j,0)\), whereas the separate
targets have length \(et\). Every separate map is onto. For
\(p=2,e=9,r=(1,2,3)\) in one phase, the exponents are
\(2,4,8\), the Smith valuations are \(0,2,6\), and the image
lengths are \(9,7,3\): length 19 inside a length-27 target.
For a ramified quadratic at \(p=5\), every positive Frobenius
power agrees on the uniformizer modulo \(p\); the joint readout
has only one copy of length two on each residue phase even
though the full two-sided comparison is still needed.

Different residue phases are handled on their integral idempotent
summands; apply this calculation separately in each. This gives
an exact local test of *one marked lift across many comparisons*,
and it shows why no compatible family of scalar lifts will supply
an absolute shtuka at the ramified place by itself. It is not a
global existence theorem or a height bound.
