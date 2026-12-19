# Many disjoint competitors at every entrance into three

**PROVED using the prime-sign inputs linked below.** In a sufficiently late
first failure on the consecutive primes with distinct winning heights
\(6,4,3,2\), fix any \(21/40<\alpha<1\) and put
\(T=\lfloor N^\alpha\rfloor\). There must be arbitrarily many
**pairwise disjoint cones of \(T+1\) top gaps** inside the terminal
support, each carrying an odd path from the same entrance depth \(u\)
up through row \(T\). Each path begins with an actual paid comparison,
with one input at least four. In each cone either the height three
continues freely all the way to \(T\), or row \(u\) has an entry at
least six. The number of cones tends to infinity uniformly over all
permitted entrance dates, positions and directions.

**REFUTED for integer strips.** It does not follow just from many free
threes that there are two possible reconstructions of the prime
orientations. A family below has arbitrarily many long disjoint
\(6\to4\to3\) routes, all giving the **same unique** sign string
for its bins, even before imposing the core test. The family drops
primality and the initial wall.

## Spatial spread of either parity

Write \(q_0=3,q_1=5,\ldots\) for the consecutive odd primes,
\(g_i=(q_{i+1}-q_i)/2\), \(A(t,i)=(D^tg)_i\) for absolute differences,
and \(W_t=A(t,0)\). Let \(W_N\ge2\) be an even first failure. Put
\(s=\max\{j<N:W_j=1\}\), \(p=N-s\). In particular
\(s=N^{1-o(1)}\) by the
[prime period bound](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-FIRST-FAILURE.md).
For each \(0\le t\le s\) consider the terminal cut
\[
                A(t,p+j),\qquad 0\le j\le s-t .
\]

**Uniform theorem.** Fix \(0<\alpha<a<b<1\) and a positive integer
\(K\). For every sufficiently large such \(N\) there is a single
dyadic \(B\in[N^a,N^b]\) with the following property. Simultaneously
for every \(0\le t\le\lfloor N^\alpha\rfloor\) and either parity,
the cut has \(K\) sites of that parity at pairwise distances greater
than \(2N^\alpha\), with pairwise distinct residues modulo \(B\).
All threshold statements concern necessary conditions on a failure.

The [occupied residue theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ODD-SUPPORT.md)
gives the interpolation used here, a rank bound from residues, and
the unconditional exclusion of a singleton odd site. One issue with
residues is that a single short interval can supply many. We use
a bound involving both coordinates of the grid and, in the other
spectral case, transfer an entire **common interval of residues**
for all interpolation terms at once.

### Binary interpolation

Put \(f_i=(q_i-1)/2\bmod2\), \(\Delta=1+S\) for forward shift over
\(\mathbf F_2\), and \(P_j(x)=\binom{x}{j}\bmod2\) on integers,
equivalently the test that every one-bit of \(j\) is present in
\(x\). The Newton polynomial of \(f_0,\ldots,f_{N+1}\) has degree
at most \(s+1\), since its coefficient of order \(r+1\) is
\(W_r\bmod2\) and all coefficients above \(s+1\) vanish. Use
this polynomial to extend \(f\) to all integers for the proof.

Let \(d=s-t\) and \(C(i)=\Delta^{t+1}f_i+e\) for \(e=0\) or \(1\).
The set \(J=\{j:0\le j\le d,\ C(p+j)=1\}\) selects the desired
parity. In this basis \(C\) has degree at most \(d\). By
[(2) of the occupied residue theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ODD-SUPPORT.md#a-truncated-pascal-column-is-a-product),
using negative binomial reflection on the second factor,
\[
 C(p+x)=\bigoplus_{j\in J}P_j(x)P_{d-j}(d-x).                 \tag{1}
\]
Indeed the product is the reduction of
\(\sum_{k=j}^d\binom{k}{j}\binom{x}{k}\) modulo two, by the
alternating partial binomial sum. It interpolates a single one at
\(j\) on \([0,d]\).

Write \(d=vB+w,\ j=hB+\ell,\ x=qB+r\) using remainders in
\([0,B)\). The product in (1) factors as
\[
 P_\ell(r)P_{(w-\ell)\bmod B}((w-r)\bmod B)
 P_h(q)P_{v-h-[\ell>w]}(v-q-[r>w]).                             \tag{2}
\]
Two different consequences of this same formula are useful.

### An attained rightmost zero

Let \(\beta\) be the supremum of real parts of nontrivial zeros of
\(L(z,\chi_4)\). Suppose first that it is attained. On a grid
\(i=q'B+r'\), \(0\le r'<B\), consider the binary rank \(\rho\) of
the adjacent row XORs of \(f\) on any complete rectangle of the
prime prefix. For \(B>t+1\), suppose each \(j\in J\) lies in one of
\(H\) prescribed quotient blocks \(\lfloor j/B\rfloor\) or one of
\(L\) prescribed residues \(j\bmod B\). Then
\[
                       \rho\le16H+8L .                          \tag{3}
\]
Assign each term to a covering block or residue. In (2), at fixed
\(h\) the vertical factor has at most four possibilities from the
two comparisons in square brackets. The translation \(x=i-p\)
allows at most two shifts of \(q'\), so the contribution to the
rank of \(C\) is at most eight. At fixed \(\ell\) sum over \(h\).
The horizontal factor is common and each of the two values of
\([r>w]\) gives one vertical sum, hence the same translations
cost at most four in total. Finally
\[
 f_i+f_{i+B}=\Delta^B f_i=\Delta^{B-t-1}C(i).
\]
The last operator kills the baseline and uses columns from only
the current and next rows. This proves (3).

The [prime rank theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-RANK-BANDS.md)
gives a width \(B\in[N^a,N^b]\) with \(\rho>56K\), taking its
requested number of distinct rows greater than \(2^{56K}\).
The rectangle fits since that number and the supplied row bound
are fixed. Greedily choose sites in \(J\), forbidding the chosen
residue and the chosen quotient block and its two neighbors at each
step. Stopping before \(K\) choices would contradict (3). The
separations exceed \(B\). The same rectangle works for both choices
of \(e\) and all the stated \(t\).

### A common residue interval off the critical line

It remains to cover \(\beta>1/2\), including an unattained supremum.
We use the [short-window mismatch theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line).
Write \(d_*(\beta)\) for the zero-density exponent called \(d(\beta)\)
there. Fix \(0<\theta<1/d_*(\beta)-1\), with \(1/0=\infty\).
In this case the conclusion even holds with
\(K\gg(\log N)^\theta\) and circular separation modulo \(B\)
of order at least \(B/(\log B)^\theta\).

Choose a dyadic \(B\in[N^a,N^b]\) with \(s\bmod B\ge B/2\) if
one exists. Then \(w\ge B/3\) uniformly for large \(N\), and put
\(\nu=0\). Otherwise take the largest dyadic \(B\le N^b\).
All bits of \(s\) at values \(B'/2\) for dyadic \(B'\) in the
band are zero. Thus \(s\bmod B<N^a\). If \(t>s\bmod B\), again
\(w\ge B/3\) and put \(\nu=0\). Otherwise set \(\nu=w+1\).
In every case \(0\le\nu<d\) and
\[
  m=d-\nu,\qquad m\bmod B\ge B/3,\qquad
  1+t+\nu\ll B^{1-\delta}
\]
for some fixed \(\delta>0\), since \(\alpha<a<b\).
The choice of \(B\) preceded the choice of \(t\).

Apply (1) to \(F=\Delta^\nu C\), of degree at most \(m\).
For \(r=x\bmod B\le m\bmod B\), a nonzero summand forces
\(j\equiv x\pmod B\). In fact the two low remainders of
\(j,m-j\) are bounded respectively by those of \(x,m-x\).
The latter sum to \(m\bmod B\), and the former sum is congruent
to it. Equality in both comparisons is forced. Consequently
\[
  F(p+x)=1,\quad x\bmod B\le m\bmod B
  \quad\Longrightarrow\quad
  \exists\,0\le j\le m,\ j\equiv x\pmod B,\quad F(p+j)=1 .         \tag{4}
\]
This fact also follows by raising the annihilator to
\((1+S^B)^{1+\lfloor m/B\rfloor}\). The indicated residue classes
have a full initial set of values for that recurrence. The restriction
on the residues matters. For \(m=1,j=0,B=4,x=2\) the product in
(1) is one although \(x\not\equiv j\pmod B\).

Among ranks \(B\le i<3B\) take a complete run beginning at
\(i\equiv p\bmod B\) of length \(\lfloor B/3\rfloor\). It lies
in the domain of (4). Every subinterval of this run of length
\(H=\lceil C_0 B/(\log B)^\theta\rceil\), for sufficiently large
fixed \(C_0\), contains an \(F(i)=1\). Otherwise
\(\Delta^{\nu+t+2}f\) vanishes at all interior starts, since an
extra difference kills a possibly constant baseline. Raising to
the next dyadic order gives a genuine period
\(P\le2(\nu+t+2)\) on this subinterval by Rule 90.
Take \(X\) to be the prime at its middle rank. The prime number
theorem gives \(X\asymp B\log B\). The prime ranks from
\([X\exp(-w'),X\exp(w')]\), \(w'=(\log X)^{-\theta}\), lie
inside the subinterval by the classical prime number theorem with
logarithmic savings, or by
[Brun–Titchmarsh as used in the grid test](gilbreath-six-sparse-grids.md#3-certify-both-packet-properties-by-regular-grids-in-prime-value).
The cited short-window theorem with exponent \(1+\theta\) excludes
this exact sign period, since \(P\le X^{1-\delta/2}\) eventually.

Use every other disjoint length-\(H\) subinterval. Transfer each
witness by (4) to \(F(p+j)=1\). At least one site of \(J\) lies
between \(j\) and \(j+\nu\), since this is a binary difference
of \(C\). Here \(\nu=o(H)\), so the resulting residues have
circular separation at least \(H/2\). This proves the claim.
Together the two spectral cases are exhaustive by the functional
equation. No lower bound on the speed of divergence is claimed
at \(\beta=1/2\).

**Prediction consequence.** Even on a single cut of depth
\(t\le N^\alpha\), a word of any dyadic period \(P\le N^\alpha\)
must have arbitrarily many spatially separated errors. Apply the
theorem with a slightly larger exponent at depth \(t+P\).
Each odd there is the XOR of the cut bits \(P\) apart, so at least
one of that pair is wrong. The same comparison works for a bounded
number of consecutive pieces with different dyadic periods by using
their largest period and discarding the pairs crossing a seam.

## The actual three and the other paths

On the requested branch, [three decreases](gilbreath-three-decreases.md)
gives \(u\ll N^{21/40}(\log N)^{-19/40}\).
The [integer strip](gilbreath-six-collatz.md#what-is-forced) gives
\(y=A(u-1,\cdot)\equiv1\pmod3\) on the terminal support. Hence
all later rows there through \(s\) are multiples of three.

Take the odd sites at \(t=T\) supplied above. Their cones use
disjoint sets of prime vertices. Trace the unique odd parent at
each step back to \(u\). Every path entry is at least three. Its
row-\(u\) comparison has positive inputs of opposite parity
congruent to one modulo three. One is at least four. If every
row-\(u\) value of this subcone is below six, that row is in
\(\{0,3\}\). Then the odd path consists of threes, follows actual
larger parents and pays zero after \(u\). With larger entries the
odd parent need not be the winner. At most one of the chosen
row-\(T\) sites is the prescribed winner there. This places many
competitors beside a putative isolated survivor. It does not force
another payment or a second sign string.

### What the actual larger parents reconstruct

The [prime-packet obstruction](gilbreath-orientation-prime-packets.md)
ensures \(u\gg\log\log N\). Indeed a terminal support of
\(s+1=N^{1-o(1)}\) gaps ending at \(q_{N+1}\asymp N\log N\)
contains the primes of some full interval \([X,X+X^\tau]\)
with \(X\asymp N\log N\) and fixed \(7/12<\tau<1\), since
the gap span is at least \(2(s+1)\). A smaller \(u\) in the
packet theorem would contradict the strip. In particular \(u\ge5\)
eventually.

Discard at most one cone meeting prime 5. Now trace the **larger**
parents from each of the same odd sites at \(T\). Each chosen
height at \(u\) is at least three and divisible by three. If it is
at least six, its top source is at least eight, since row 1 and
row \(u\) are both paid. If it is three, it remains three through
\(T\), paying nothing further in this cone. In particular these
two alternatives hold for actual winners even when other sites in
a cone exceed three.

For any source \(G\le7\), the parents at \(u\) must therefore be
four and one. The larger parent is at most six by the first
payment, and the two heights are positive and \(1\bmod3\).
Write \(H_1\) for the winner's row-one height and \(r\) for its
first date at four. The possible triples satisfy
\[
    (G,H_1,r)\in\{(6,4,1),(6,5,2),(6,5,3),(7,4,1),(7,5,2)\}.
\]
Here is the local version of the
[small-prime test](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-POWER-PERIODS.md#a-raw-gap-of-at-least-ten-throughout-the-proposed-wedge).
A source of five would pair with one and require a repeat of five
or one to keep four at row 2. Neither can repeat, since two equal
nonzero steps modulo three would hit zero. A source seven cannot
pair with one by the same test, as \(7\equiv1\bmod3\).
This leaves \(H_1\) equal to four or five. A five from seven and
two cannot persist at row 2, since neither gap can repeat. A five
from six and one can persist there only by repeating six. It cannot
persist at row 3, since then four supporting gaps would all be
\(1\bmod5\) by zero-payment divisibility. The five prime vertices
would hit zero modulo five.

Each small winner specifies a reconstruction of the **whole**
terminal orientation word. Given the ordered bins \(k_i\) in
\(q_i=6k_i-1+2z_i\), retain \(u\), the start of the \(u\)-gap
support of its four, \(r\), and the position and ordered values
of its first pair of gaps. That pair determines its three vertex
signs from \(g_i=3(k_{i+1}-k_i)+z_{i+1}-z_i\), since at least one
gap is nonzero modulo three. For \(r=3\), the forced repeat on
the six side pins a fourth sign. Thus at least \(r+1\) consecutive
signs are known. On this support all of \(D^r g\) is divisible
by four, by the free four up to \(u-1\). Extend in either direction
by one sign at a time. The two choices change one extreme gap of
the new \((r+1)\)-gap window by one, hence its apex by exactly
one in absolute magnitude. At most one choice passes modulo four.
After completing the core, extend through the rest of the terminal
word with the same rule modulo three at depth \(u-1\), as in
[the orientation decoder](gilbreath-six-collatz.md).

Consequently either many disjoint actual winners come from sources
at least eight, or many disjoint small winners give compatible
reconstructions. More precisely, for any fixed \(K\), start with
\(2K+1\) sites to force at least \(K\) of one kind. All small
reconstructions must return the same word. The argument preserves
the preceding separation and, when applicable, logarithmic count.

## One reconstruction with arbitrarily many free threes

**PROVED for integer half-gaps.** Choose a large dyadic \(M\ge8\).
Concatenate blocks \((6,2,6,7)\) or \((6,5,6,7)\) starting at
indices \(j=0,4,8,\ldots,M\). Use the first type at 0 and 4,
the second at \(M\), and truncate to \(M+2\) gaps.
Take \(z=1100\) repeated, with the final truncation to \(M+3\)
vertices. Then \(g_i=3d_i+z_{i+1}-z_i\) with the respective bin
steps \((2,1,2,2)\) and \((2,2,2,2)\). These describe increasing
integers \(6k_i-1+2z_i\) with \(k_{i+1}-k_i=d_i\).

The row \(y=Dg\) consists of ones except for a pair of fours
at \(j,j+1\) for each first-type block. For the first seven steps
\((2,1,2,2,2,1,2)\), the strip condition \(Dg\equiv1\pmod3\)
alone leaves just \(11001100\). Indeed after the first three
steps the possibilities are \(1010,1100\). After the first five
they are \(101001,110011\), and at the seventh only the second
extends. Each further step has at most one extension by the
[one-bit fold rule](gilbreath-six-collatz.md#one-new-sign-or-rejection),
and the displayed word works.

Choose any number of further first-type blocks separated from each
other and the end by more than \(L+4\) gaps. For each of their starts
\(j\), \(g_{j+1},g_{j+2}=2,6\) gives \(y_{j+1}=4\), followed by
at least \(L\) ones. Thus \((D^r y)_{j+1}=3\) for every
\(1\le r\le L\), on disjoint cones. All these cores decode the
same orientation. Yet \(D^M y=3\), because after subtracting one
and dividing by three the binary row has endpoints one and zero,
and \(M\) is dyadic. Its unique backwards winner follows a free
three to a four beside a one, then a six beside a two. No claim
is made about primality, an initial safe wall, or an actual first
failure in this example.

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/gilbreath_terminal_parity_spread.py`.
The [checker](../04-computation/experiments/gilbreath_terminal_parity_spread.py)
compares (1)–(2) with the Newton expansion on 408,672 choices
including negative arguments and checks 86,904 mixed covers on
24,552 translated binary grids. It exhausts the 69 family members
at \(M=8,16,32\), with 334 displayed free routes, exhaustively
propagating all initial bit pairs. It also checks that the shorter
bin prefix still has two lifts and that dropping the residue cutoff
in (4) admits failures. Separately it checks all \(12^6\) six-gap
words on \(1,\dots,12\), retaining those whose prefix sums with zero
miss a residue modulo both three and five, whose row four is the
pair four and one in either order, and whose winning source is at
most seven. All five listed triples appear among the 220 survivors.
