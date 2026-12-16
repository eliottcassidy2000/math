# Two Fibonacci tests of center rank from eastern collisions

**PROVED reductions.** A two-lag binary matrix forces all its short
relations into a single rational direction. A separate test of the
ordinary signed time cut works at arbitrarily sparse levels in a
Zeckendorf tree. Both can use only the [thirty eastern collision
reads](rule30-rank-flip.md) for a center change. **OPEN** whether
the exceptional direction is excluded or the signed average cancels
as required on the actual orbit.

Use the Rule 30 seed \(x_0(j)=[j=0]\), black equal to one,
\(x_{t+1}(j)=x_t(j-1)\oplus (x_t(j)\lor x_t(j+1))\). Put
\[
 c_t=x_t(0),\quad N_t(j)=x_t(j)x_t(j+1),\qquad
 f_t=N_t(1)\oplus N_{t+1}(2).
\]
The [four-site certificate](rule30-rank-neighbor.md) implies that
a prefix of \((c,f)\) periodic from \(T\) with period \(p\) has
length at most \(2T+10p\). This is where the physical left edge
enters the first theorem. The [free-strip counterexamples](rule30-rank-mask.md)
explain why a comparable transfer from a single arbitrary binary
encoder would need more information.

## 1. The exceptional direction of the two-lag matrix

Write \(F_0=0,F_1=1\). Choose \(a=F_n,b=F_{n+1}, n\ge3\), and set
\(L=a+b-1\). For a scalar sequence \(u\) make a binary matrix
\(M_d(u)\) of width \(d\ge1\) from the rows
\[
 (u_{t+j}\oplus u_{t+h+j})_{0\le j<d},
 \qquad h\in\{a,b\},\quad 0\le t<L-h.
\]
Put \(C=M_d(c), G=M_d(f), J=\operatorname{rank}_2[C\ G]\).
One can form \(C\) by XORing the local flip readings along each
edge interval, using \(c_0\oplus c_1=0\) at time zero. Every
entry thus uses only strictly eastern products and a seed constant.

**Theorem.** Suppose
\[
                       L-d+1>10\cdot2^{2d-1}.                     \tag{1}
\]
All polynomial relations \(CA+GB=0\), with the two length-\(d\)
vectors interpreted as coefficients in ascending order, are
proportional over \(\mathbb F_2(S)\). There can be many polynomial
multiples. In particular

* any relation with \(B\ne0\) forces \(\operatorname{rank}_2 C=d\),
* if \(C\) is deficient, \(G\) has full rank and its column space
  intersects that of \(C\) trivially, so \(J=d+\operatorname{rank}_2 C\),
* the vertical stack of \(C,G\) has rank \(d\).

Thus **one cross-relation involving the moving product bit would
transfer every pivot to the center** at that width. At the opposite
extreme, if there are no relations, the center also has full rank.
The only possible failure involves pure center relations. The
claim is about the direction of the kernel, not its dimension.

### Why two lags and one direction suffice

The two lags give a tree on the starts \(0,\ldots,L-1\). On the
circle of \(a+b\) vertices addition of \(a\) is one cycle by
coprimality, and its undirected edges have ordinary differences
\(a,b\). Delete the final vertex. What remains is exactly our path.
Thus adding rows along paths recovers **the whole row space of
adjacent differences**, also for the horizontal concatenation.
One fewer start deletes two nonadjacent vertices from the cycle
and disconnects it. This sharpness concerns the graph only.

The same argument works for any two coprime lags at least two.
It allows base dates past the shorter lag. To impose the additional
restriction \(t+j<h\), one can instead use the
[three-lag Fibonacci tree](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-FIBONACCI-LAGS.md)
with \(d=r+1\) and \(L\) replaced by that tree's number of
vertices. The rest of the proof needs just connectivity.

Each relation says \(A(S)c+B(S)f\) is constant on \(0\le t<L\),
where \(S\) is forward shift. Given two such relations with
coefficients \(A,B\) and \(A',B'\), apply the adjugate matrix
of shifts. On \(0\le t<L-d+1\), both coordinates of
\[
                         (AB'+A'B)(S)(c,f)
\]
are constant. If the determinant polynomial were nonzero then
multiplying by \(1+S\) gives a common monic recurrence of order
\(e\le2d-1\) at starts \(0\le t<L-d\). Extend from its first \(e\)
letters. The extension agrees through length at least \(L-d+1\).
Its shifts lie in the binary span of the first \(e\) shifts, hence
have onset plus period at most \(2^e\), even for the vector word.
The physical prefix bound gives \(L-d+1\le10\cdot2^e\), a
contradiction. This proves proportionality. A pure center relation
would be independent of any relation with \(B\ne0\). A common
kernel vector of the vertical stack would give two independent
relations, proving the stated consequences.

For the vertical stack alone the weaker \(L>10\cdot2^d\)
suffices by applying \(1+S\) directly to the common relation.
The proof applies at **every** sufficiently large Fibonacci index,
including \(n=2^s\). It works with \(d\) of order \(\log L\).

### A test that uses the mixed ranks

Along any sequence satisfying (1) with \(d\to\infty\), set
\[
 B_d=\begin{cases}
 d &\text{if some relation has a nonzero second component},\\
 J-d &\text{otherwise}.
 \end{cases}
\]
Then \(B_d=\operatorname{rank}_2 C\) exactly. In the second case
\(G\) contributes \(d\) independent columns modulo \(C\).
Equivalently one can measure relations between the two tables
of \(f\) and \(f\oplus c\), changing coefficients by
\((U,V)\mapsto (V,U+V)\).

The center is nonperiodic iff \(B_d\to\infty\). Eventual periodicity
with onset \(T\) and period \(p\) bounds the shift span by \(T+p\).
Conversely for every fixed width a persistent dependence on arbitrarily
large prefixes supplies a fixed nonzero relation by finiteness.
Taking adjacent differences gives a monic recurrence and hence
eventual periodicity. Larger width retains the earlier columns.
In particular if the center is eventually periodic then **all**
sufficiently late relations between the two mixed tables must have
\(U=V\), with \(J-d\) bounded. A bound \(J-d\to\infty\) alone
would suffice, though there is no such estimate here.

## 2. A Zeckendorf test for the original signed matrix

This part is about real fourth moments. It is independent of (1).
In the notation of the [binary staircase](rule30-rank-staircase.md),
take \(w=2^k,q=2^\ell,\ k,\ell\to\infty\) and
\[
 A_{xy}=(-1)^{c_{wq+x+wy}},\quad
 P=\frac{\|AA^\top\|_F^2}{(wq)^2},\qquad D=P^{-1}.
\]
Replace each sign by the product of flip signs from the start of
its column if desired. All rectangle signs remain unchanged by the
[flip identity](rule30-rank-flip.md#transferring-rank-without-the-starting-color).

### Two sums of the same simplex array

The weight-\(r\) subsets of \(n\) positions number \(\binom nr\).
With no consecutive marks the count is \(\binom{n-r+1}{r}\).
For positions \(1\le j_1<\cdots<j_r\le n\) separated by at
least two, the numbers \(j_i-(2i-1)\) are weakly increasing
between zero and \(n-2r+1\). Reversing gives a Ferrers diagram
in an \(r\)-by-\((n-2r+1)\) box. Equivalently the two counts
are \(S_r(n-r+1), S_r(n-2r+2)\) for
\(S_r(x)=\binom{x+r-1}{r}\) in the legal ranges. Summing gives
\(2^n,F_{n+2}\) respectively. Compare the
[aligned two-cut ranks](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-FIBONACCI-CUTS.md)
and [path monomials of the neighbor](rule30-rank-ferrers.md).
Here the Ferrers count sets the weights in a partition of **one**
matrix. Each square of evidence is a four-entry sign test.
The [parity-mask matrix](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-FIBERS.md)
uses a different observable.

Use ordinary Zeckendorf weights \(1,2,3,5,\ldots\), one copy
of each, starting at \(F_2\). Legal length-\(n\) words address
\([0,F_{n+2})\) bijectively, by splitting off the largest digit.
For each axis choose the least **odd** length with capacity at
least its size. This convention permits the last free decision to
consume just one digit. The capacities \(W,Q\) are less than
\(3w,3q\) respectively, by the two-step Fibonacci recursion.
Pad \(A\) with zeros to \(W\) by \(Q\). Its normalized rectangle
average becomes
\[
                     p_{00}=(wq/WQ)^2 P.                          \tag{2}
\]
This known factor is bounded below by \(1/81\). Padding contributes
zero on any rectangle touching it.

Read each axis from the low end. At a **free decision** read 0
or read 1 and skip the forced following zero if present. With
\(m\ge1\) slots left, the child proportions are
\(F_{m+1}/F_{m+2}, F_m/F_{m+2}\), both in \([1/3,2/3]\).
Thus every path admits decision number \(i+1\) when \(2i<n\).
The decision depth may differ from the raw digit position.

### A contraction allowing unequal splits

Take \(i,j\) free decisions on the two axes. Choose one uniform
padded row and column independently to select their prefix blocks.
Inside those blocks let \(p_{ij}\) be the mean rectangle sign with
two fresh independent uniform indices per axis, averaged over
blocks. For \(K_{ij}\) use one fresh index from each of the two
children on each axis. **Keep the original block probabilities.**
Conditioning two independent starts on having matching prefixes
would bias the blocks differently.

For any interior step the following inequalities hold.
\[
 \begin{split}
 p_{ij}&\le p_{i+1,j}\le3p_{ij}\quad\text{and similarly on columns},\\
 p_{ij}&\le \tfrac89 p_{i+1,j+1}+\tfrac{16}{81}K_{ij},\\
 |K_{ij}|&\le\tfrac94 p_{i+1,j+1}.                              \tag{3}
 \end{split}
\]
For the first line use column Gram matrices normalized by block
area. The parent Gram is the weighted mean of the child Grams.
Convexity of squared Frobenius norm gives monotonicity and their
nonnegative inner product gives the factor three.

For the second line work in one block with row masses \(u_i\)
and column masses \(v_j\), locally indexed by 0 and 1. Let \(d_{ij}\)
be quadrant rectangle averages, \(D_*=\sum u_iv_jd_{ij}\),
\(a\) the parent average, \(K\) its cross average and
\(\alpha=u_0u_1v_0v_1\). Two rows from distinct children and two
columns in the same child \(j\) give a Gram inner product bounded
by \((d_{0j}+d_{1j})/2\). The analogous bound holds on the other
axis. The four different quadrants give
\(|K|\le(\prod d_{ij})^{1/4}\le\sum d_{ij}/4\) by two Frobenius
Cauchy–Schwarz inequalities applied around the rectangle, normalizing
each quadrant by the square root of its area. Expanding the four
possibilities for child equality yields
\[
 a\le \sum_{ij}(u_iv_j-\alpha)d_{ij}+4\alpha K .
\]
Indeed the coefficient is
\(u_i^2v_j^2+u_0u_1v_j^2+u_i^2v_0v_1\).
Since \(\sum d_{ij}-4K\ge0\), replace \(\alpha\) by its lower
bound \(4/81\) in the deficit. Use
\(9D_*/4\le\sum d_{ij}\le9D_*\) and average. This proves (3)
even when \(K\) is negative. Equal halves in this calculation
recover the sharper binary coefficient \(3/4\).

### Exactly which sparse levels suffice

Take **any fixed list** \((i_s,j_s)\) strictly increasing in both
coordinates. Each fixed level is eventually interior. With \(m\)
indexing the sequence of growing cuts,
\[
 \boxed{ D_m\to\infty\quad\Longleftrightarrow\quad
   \liminf_{s\to\infty}\limsup_{m\to\infty} K_{i_s,j_s}\le0.}       \tag{4}
\]
Necessity follows from \(|K_{ij}|\le (9/4)3^{i+j+2}p_{00}\).
For sufficiency select any \(h\) levels in the list with inner
limsup at most \(\epsilon>0\). Monotonicity bridges the gaps.
Iterating (3) gives
\[
            \limsup_m p_{00}\le(8/9)^h+(16/9)\epsilon .
\]
Let \(h\) grow and then \(\epsilon\) decrease to zero, using (2).
Thus the level pairs may be \((2^s,2^s)\), \((F_{s+2},F_{s+2})\)
or \((2^s,F_{2^s+2})\). The order of limits matters. One moving
level at the end of the tree is not the criterion.

By the [original signed-cut implication](rule30-rank-staircase.md)
on balanced binary cuts this would give nonperiodicity and limiting
balance. Even full binary rank can coexist with bounded effective
rank, as the identity bits and their nearly constant sign matrix
demonstrate. Neither implication on its own is a running-time lower
bound of the size in the third prize.

## 3. Exact finite checks

Use [the checker](../04-computation/experiments/eight_rule30_fibonacci.py)
with Python 3.10 or later and NumPy. The generator is
[eight_rule30.cpp](../04-computation/experiments/eight_rule30.cpp).

    c++ -std=c++17 -O3 04-computation/experiments/eight_rule30.cpp -o /tmp/eight_rule30
    /tmp/eight_rule30 8388608 /tmp/eight_rule30.bin
    python3 -B 04-computation/experiments/eight_rule30_fibonacci.py /tmp/eight_rule30.bin

The SHA-256 check pins the input. A separate forward update using
whole-integer rows reproduces the first 76,000 center entries and
computes \(f\). Binary elimination compares the two-lag row space
to the unit-step space for the whole concatenation, tests (1) for
all eligible \(d\) at \(3\le n\le23\), and includes a constant
first channel and two identical channels as failure controls.
The following independent width choices exceed the guaranteed
logarithmic range. Here \(V\) is vertical stack rank.

| Lags | Width | Rank of \(C\) | Rank of \(G\) | \(V\) | \(J\) |
|---|---:|---:|---:|---:|---:|
| 21, 34 | 26 | 26 | 26 | 26 | 51 |
| 144, 233 | 187 | 187 | 187 | 187 | 373 |
| 987, 1597 | 192 | 192 | 192 | 192 | 384 |
| 6765, 10946 | 192 | 192 | 192 | 192 | 384 |
| 28657, 46368 | 192 | 192 | 192 | 192 | 384 |

For the signed experiment the checker tests (3) locally on every
three-square sign matrix with an unequal split and all two-square
matrices over \(\{-1,0,1\}\). It also checks a complete 32 by 32
center Gram matrix against the one reconstructed from eastern
products without any column starting colors. The following cuts
are square, with \(k=\ell\). The Gram numerators are integers
and the \(K\) entries below are rounded. All matrix products in
the implementation involve integers of absolute accumulation below
\(2^{53}\), including intermediate dot products and squares.
Weighted averages are computed as exact rational numbers.

| Width | Capacity | \(\|AA^\top\|_F^2\) | \(D\) | \(K_{11}\) | \(K_{22}\) | \(K_{44}\) | \(K_{88}\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 610 | 33,351,232 | 128.780 | −3.94e−7 | 3.82e−7 | −7.28e−6 | — |
| 1024 | 1597 | 2,146,133,536 | 512.322 | −9.77e−7 | 2.95e−6 | −8.69e−9 | — |
| 2048 | 4181 | 17,172,272,960 | 1024.453 | 3.61e−8 | −7.24e−7 | −3.34e−7 | 1.17e−5 |

A dash means the requested pair is outside the guaranteed free
decision range. The finite signs change in both directions.
The needed asymptotic estimate in (4) remains open.
