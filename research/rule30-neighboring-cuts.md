# Growing cut ranks near the center of Rule 30

**PROVED for the single seed.** At almost every width, all but at most one
column in a growing neighborhood of the center have unboundedly growing
binary rank. The exceptional column may depend on the width and may be
the center. No center-only lower bound tending to infinity follows.

For a binary or vector-valued sequence \(u\), let \(R_w(u;M)\) be the
\(\mathbb F_2\)-rank of the matrix with rows
\[
 U_w(m)=(u_{mw},\ldots,u_{mw+w-1}),\qquad 1\le m\le M+1,
\]
flattening vector entries into bits. This is the cut used in the
[eight-way center experiment](rule30-eight-center.md), here with a specified
number of rows. Write \(a_t(j)\) for Rule 30 from a single black cell at
zero and \(u_j(t)=a_t(j)\).

**Quantitative statement.** Fix integers \(M\ge2\), \(s\ge1\), and put
\[
 D=M^2,\qquad L=1+\lfloor\log_3(M/2)\rfloor .
\]
For the trace \(u(t)=(a_t(0),a_t(0)\vee a_t(1))\), or for the raw pair
\((u_0,u_1)\), one has
\[
 \boxed{2\big(R_k(u;M)+R_{k+s}(u;M)\big)\ \ge\ L+1}
 \qquad\text{if } k\ge s(2D+2^D).                         \tag{1}
\]
For any two fixed positions \(a<b\), the same rank bound holds for
\(u=(u_a,u_b)\) provided
\[
                 k\ge |a|+s(2D+2^{b-a}2^D).                \tag{2}
\]

In particular take large integer \(K\) and
\[
 M=\left\lfloor\sqrt{(\log_2 K)/4}\right\rfloor,
 \qquad A=\lfloor(\log_2 K)/16\rfloor .
\]
In \([K,K+\lfloor\sqrt K\rfloor]\), **at most**
\(\binom{2A+1}2\) widths \(w\) admit two distinct sites \(|j|\le A\) with
\(R_w(u_j;M)<(L+1)/8\). Thus outside this exceptional set, all but
at most one site have rank \(\Omega(\log\log K)\), already among the
first \(M+1\) positive rows. Indeed (2) holds for every pair of sites
and every pair of widths in this interval since its right side is at
most \(A+2D\sqrt K+K^{7/8}\). The same pair of sites cannot be bad at
two widths by (1) and subadditivity of rank under concatenation. A
union bound proves the assertion. Partitioning a dyadic band
\([K,2K)\) into such short intervals, with parameters fixed at \(K\),
gives at most \(O(\sqrt K\log^2 K)\) exceptional widths in the band.

Even taking \(k=8^j\) and \(s=1\) in (1) leaves open which of the two
cuts carries the growth. For comparison the Thue–Morse word has rank
at most two at every binary power width, since its entry at \(m2^j+r\)
is the XOR of the entries at \(m,r\) for \(0\le r<2^j\). No claim of
nonautomaticity in a fixed base follows here.

## From two cut ranks to a common period on many intervals

This part works for any vector-valued binary word. Concatenate each row
of width \(k\) with the next row, obtaining length-\(2k\) words \(Y_m\)
for \(1\le m\le M\). At width \(k+s\) concatenate again and truncate the
last \(2s\) entries, obtaining \(Z_m\) of the same length. Their respective
row-space dimensions \(r,t\) satisfy
\[
             r\le 2R_k(u;M),\qquad t\le2R_{k+s}(u;M).
\]
Write the words in bases of their respective spaces with coefficient rows
\(a_m\in\mathbb F_2^r,b_m\in\mathbb F_2^t\). The starting positions differ
by \(sm\), so \(Z_m(i)=Y_m(i+sm)\) wherever both sides are defined.

Form the rows
\[
             W_m=(X^m a_m,b_m)
\]
over \(F=\mathbb F_2(X)\). Call an index good if \((a_m,0)\) belongs to
their \(F\)-span and bad otherwise. The variable \(X\) represents the
forward shift by **\(s\)** entries.

**Good rows.** There is one positive integer \(p\le s2^D\) such that
for every good \(m\),
\[
               u_n=u_{n+p}\quad
               (mk+sD\le n<(m+1)k+sD).                     \tag{3}
\]
To see this, choose any nonsingular minor of size the rank \(d\) of
the polynomial matrix and let \(\Delta\) be its determinant. Use the
empty determinant 1 if \(d=0\). The selected rows are a basis, and
restriction to the selected columns is injective on their span. Thus
the adjugate formula expresses \(\Delta(a_m,0)\) for each good \(m\)
as a polynomial combination of the selected rows, with coefficients of
degree at most \((d-1)M\) when \(d>0\). The total degrees are at most
\(dM\le D\).

Apply the identity to the vector of basis words, using shifts by \(s\).
Every selected row evaluates to zero by the overlap identity wherever
its shifted indices are in range. Hence
\[
               \Delta(X)Y_m(i)=0\qquad(0\le i<2k-sD).
\]
Write \(\Delta=X^v g\) with \(g(0)=1\). For \(\deg g>0\), multiplication
by \(X\) is a unit modulo \(g\), so \(g\) divides \(1+X^q\) for some
\(1\le q\le2^{\deg g}\). For \(g=1\) take \(q=1\).
Multiplying the recurrence by \((1+X^q)/g\) and starting at \(i-vs\)
gives \(Y_m(i)=Y_m(i+sq)\) for \(sD\le i<k+sD\). Indeed the first base
index is nonnegative and the last is below \(k+sD+sq\le2k-sD\).
This proves (3) with the same \(p=sq\) for all good indices.

**Bad rows.** Any collection of bad indices in which each exceeds the
sum of its predecessors has size at most \(r+t-1\), provided the
collection is nonempty. Choose a vector \((f,h)\in F^r\times F^t\)
in the right kernel of the matrix of \(W_m\) such that
\(a_m f\ne0\) simultaneously for the bad indices. For each bad index
the vanishing condition is a proper subspace of the kernel by row
space duality. Finitely many proper subspaces cannot cover a vector
space over the infinite field \(F\). Now
\[
                 X^m a_m f=b_m h,
 \qquad m=\deg(b_m h)-\deg(a_m f),
\]
where the degree of a nonzero rational function is numerator degree
minus denominator degree. The degrees of nonzero binary combinations
of the entries of \(f\) take at most \(r\) values, since functions of
distinct degrees are linearly independent over \(\mathbb F_2\). The
same bound is \(t\) for \(h\). Put the two degree sets on opposite
sides of a bipartite graph and join the realized pair for each selected
index. A cycle would give a signed sum of its edge labels equal to
zero by telescoping. Its largest label is too large. The graph is
therefore a forest, proving the claim.

## Why Rule 30 supplies the bad indices

For \(j=0,\ldots,L-1\) put \(z=3^j\). We claim some index in
\([z,2z]\subseteq[1,M]\) is bad. Otherwise (3) holds throughout
\[
             [U,(2z+1)k+sD),\qquad U=zk+sD.
\]
At the center this includes all integer dates \([U,2U+p]\). Agreement
of the masked pair with its translate by \(p\) would give agreement
down to site \(-U-p\) at date \(U\) by
\[
        a_n(i-1)=a_{n+1}(i)\oplus(a_n(i)\vee a_n(i+1)).
\]
The first inverse step uses only the masked pair and each step costs
one date. That site is white at date \(U\), black at date \(U+p\).
The raw adjacent pair also determines the masked pair.

For separated positions use the
[finite interior decoder](../05-knowledge/results/rule30_two_spatial_columns_finite_rim_decoder_20261211.md).
Put \(H=2^{b-a-1}\). Condition (2) gives \(U\ge |a|\), and the agreement
interval includes all dates through \(E=2U+a+2Hp\). Among dates
\(U+ip\), \(0\le i\le H\), two dates \(u<v\) have identical interior
states on \((a,b)\). The boundary histories from those dates agree
for \(E-v+1\) ticks by repeated lag-\(p\) agreement. Evolving the
interior thus gives equal histories at sites \(a,a+1\) for that long.
As \(E-v\ge a+v\), the inverse rule gives equality at site \(-v\)
at dates \(u,v\), again impossible.

One bad index from each interval forms the required collection, since
\(2\sum_{i<j}3^i=3^j-1\). Thus \(L\le r+t-1\), proving the rank
bounds. This use of the moving edge complements the
[lag-two burst tradeoff](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-TRADE8.md).
The period obtained from the polynomial minor can depend on the cuts,
so the argument uses a deadline valid for every lag.

## What this implies for any putative center period

If site zero were eventually periodic with any fixed onset and period
\(p\), its cut rank would be bounded by \(p\) for all sufficiently
large widths. Thus **every other fixed site** must have rank tending
to infinity outside a set of widths of density zero, with the bound
above simultaneously in the growing neighborhood. More precisely
for each fixed \(b\ne 0\), at least one of the two widths \(8^j\)
and \(8^j+1\) gives rank \(\Omega(\log j)\) at \(b\) for all
sufficiently large \(j\). This follows by (2) and subadditivity,
since the center contributes at most \(2p\) to the two ranks.
It is a constraint on a putative periodic center. It does not
exclude one.

## Finite controls

The proof above has no computational premise. The
[checker](../04-computation/experiments/eight_rule30_neighbors.py) uses
only the Python standard library.

```sh
python3 04-computation/experiments/eight_rule30_neighbors.py
python3 -O 04-computation/experiments/eight_rule30_neighbors.py
```

It constructs the rank witness by exhaustive polynomial minors and
checks the recurrence and the claimed period on the full good intervals.
Synthetic words include constants, period three, an isolated pulse and
a perturbed periodic word, at \((M,k,s)=(2,32,1),(3,1100,2),(4,66000,1)\).
For the last parameters the period-three case has no bad rows, determinant
\(X+X^4\) and period three. The isolated pulse has bad rows 1 and 2 only.
An algebraic control has four bad labels \(1,2,3,4\) on a four-cycle with
\(r=t=2\), showing why the restriction to rapidly growing labels matters.
A Thue–Morse control checks the low dyadic ranks. From 7000 ticks of
the singleton the checker tests both center-pair versions at three
settings and all 5250 separated deadlines for sites in \([-3,3]\),
starts \(4,10,31,63,100\) and lags 1 through 50. A signed-site update
independently checks the first 100 ticks.
