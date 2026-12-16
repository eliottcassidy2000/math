# A moving pair of collisions determines the eastern neighbor after four black dates

**PROVED with a FINITE-EXACT graph certificate.** Use Rule 30 on the
integer line, with black equal to one and
\(x_{t+1}(j)=x_t(j-1)\oplus(x_t(j)\lor x_t(j+1))\).
The single seed has \(x_0(j)=[j=0]\). Write
\[
 c_t=x_t(0),\qquad e_t=x_t(1),\qquad
 N_t(i)=x_t(i)x_t(i+1),\qquad
 f_t=N_t(1)\oplus N_{t+1}(2).
\]
The extra observation is one bit, the XOR of two products one tick
and one site apart. If two histories have the same \((c,f)\) over a
finite interval, they have the same \(e\) from the **fourth** black
center date of that interval through its last date. The black dates
need not be consecutive. With matching initial four-site rows the
conclusion holds from the first date without a color hypothesis.

For the single black seed, a length-\(L\) prefix of \((c,f)\) with
period \(p\ge1\) from onset \(T\) satisfies
\[
                            L\le 2T+10p.                         \tag{1}
\]
In particular the pair is nonperiodic. Any proposed periodicity of
the center forces nonperiodicity of the moving XOR alone. The test
below also gives an all-scale rank theorem from nonlinear block
currents on sites \(0,1,2,3\), up to two explicit boundary bits.
The [center question](https://rule30prize.org/) remains open.

This uses time displacement alongside the spatial observations in
[the three-bit collision test](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-18.md).
The successful two-bit label here includes the center itself.

## A four-site certificate

Track sites \(0,1,2,3\), low bit first, allowing any exterior inputs
\(l,r\) at each tick. The local rule gives the successors
\[
 z'=((2z+l)\mathbin{\mathrm{XOR}}(z\mathbin{\mathrm{OR}}
       \lfloor z/2\rfloor\mathbin{\mathrm{OR}}8r))\bmod16 .
\]
Label a transition by \(z_1z_2\oplus z'_2z'_3\), with subscripts
denoting bit positions. Form the directed graph of ordered pairs
of states with equal low bits. Permit simultaneous transitions only
when their labels agree. Even at the **last observed date** a graph
edge exists. The next low bits could be different in the histories,
but changing the two free western inputs to make these low bits
equal does not affect the observed transition label.

The [checker](../04-computation/experiments/eight_rule30_neighbor.py)
gives 128 vertices and 288 edges. Let \(A\) consist of the 92 vertices
with an outgoing edge, and \(R\) the 36 reachable from the diagonal,
including the diagonal. Every vertex of \(R\cap A\) agrees at site
one. Inside \(R\), the numbers permitting paths of lengths at least
zero, one, two and three are 36, 24, 18 and 16. Only the diagonal
allows three or more. Thus once in \(R\), all four sites agree except possibly
on the last two observed dates.

On \(U=A\setminus R\), let \(b(s)\) be the common low bit of a pair.
Start at \(w(s)=b(s)\) and iterate
\[
 w_{\rm new}(s)=b(s)+\max(\{0\}\cup
                  \{w(t):t\in U,\ t\to s\}).
\]
The checker verifies a fixed point with counts 18, 26, 16, 8 at
weights 0, 1, 2, 3 respectively. The weight bounds the number of
black dates on every path in \(U\) ending there by induction. Since
\(R\) is forward closed, after four black observations the path must
be in \(R\cap A\). This proves the transfer.

**Sharpness for controlled strips.** The paired path
\((3,7),(13,1),(5,3)\) has three black observations with matching
transition labels, including a permitted edge from the last pair.
The eastern neighbors disagree at the third date. Without the
transition label even a common initial state and alternating center
can leave a recurrent ambiguity. The paired loop
\[
 (0,0),(1,1),(2,2),(7,7),(0,8),(1,13),(2,4),(7,7),(0,0)
\]
has a visible disagreement at its seventh date. Either branch can
be used at each return, so an alternating center can coexist with
a nonperiodic visible sequence in this relaxation. No realization
of this loop by the single seed is claimed.

## Deadline from the physical seed

For every pair of equal \((c,e)\) windows at dates \(a<b\), their
length is at most \(b\). Indeed solve
\[
 x_t(j-1)=x_{t+1}(j)\oplus(x_t(j)\lor x_t(j+1))
\]
one column west at a time. A longer window recovers equality down
to site \(-b\) in the starting rows, reached only at date \(b\).
This is the [left-edge decoder](rule30-clock-gaps.md).

Suppose \(L>2T+10p\). If the first \(p\) center dates from \(T\)
are all white, the whole suffix is white. This is impossible. In
fact \(T>0\) and the first black site to the east at age \(T\) is at
\(v+1\le T\). By the [white starting-row formula, equation (5)](rule30-clock-gaps.md),
for \(0\le m<L-T\) the bit at \(-m\) at age \(T\) is
\([m>v][m\text{ odd or }m=v+1]\). The odd one of \(T+1,T+2\)
contradicts the western support bound.

Otherwise compare the prefix with its translate by \(p\) starting
at \(T\). The fourth black date is \(T+r\) with \(r\le4p-1\).
The transfer gives equal \((c,e)\) windows from \(T+r,T+p+r\) of
length \(L-T-p-r\). The decoder forces
\(L\le 2T+2p+2r\le2T+10p-2\), proving (1).

## The current test

For dyadic duration \(h=2^i\ge4\) put
\[
 Qx(j)=x(j-1)\oplus x(j)\oplus x(j+1),\qquad
 C_i(t)=\bigoplus_{l=0}^{h-1}Q^{h-1-l}N_{t+l},\qquad
 R_i(t)=C_i(t+1)\oplus Q C_i(t).
\]
Let \(D_i(t)=(c_t,f_t)\oplus(c_{t+h},f_{t+h})\).
For \(0\le t<h\) the two coordinates are exactly
\[
 D_i(t)=\left(C_i(t,0),\quad
 R_i(t,1)\oplus R_i(t+1,2)\oplus[t\in\{h-3,h-1\}]\right).
                                                                    \tag{2}
\]
Indeed \(Q^h\) is the XOR of the three shifts by \(-h,0,h\).
Unrolling \(x_{t+1}=Qx_t\oplus N_t\) gives the first coordinate
by support. Cancellation gives \(R_i(t)=N_{t+h}\oplus Q^hN_t\).
The two eastern translates are outside support. The western term
\(N_t(1-h)\) is one precisely at \(h-1\), since the two westernmost
sites are black. In \(N_{t+1}(2-h)\) the first possible date is
\(t=h-3\), again giving one. At the remaining two dates the product
includes the site two steps inside the left edge, which is white
at every age at least two by direct update. Thus (2) needs only
the stated four spatial sites of \(C_i\) through time \(h+1\).

For each \(r\ge1\) and \(H=2^b\ge\max(4,2r)\), some
\(b\le i\le b+r+4\) gives full column rank \(r+1\) for
\[
             (D_i(t+j))_{0\le t<2^i+r,\ 0\le j\le r},
\]
stacking the two coordinates as separate rows. Indeed if all these
tests failed, the [overlap argument](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-SEAMS.md#proof-of-gluing)
would force a prefix of length \(32H2^r\) with onset \(T\) and
period \(2Hp\), where \(T+p\le2^r\). But (1) bounds its length by
\(2T+20Hp\le20H2^r\). To read the extra dates in a test use
\(D_i(h+s)=D_i(s)\oplus D_{i+1}(s)\) for \(s<2r\), reducing both
terms to (2). In addition all positive-lag differences of the joint
word are linearly independent as vector sequences on every tail.
Any finite dependence would give a common monic forward recurrence
by taking the largest lag and hence eventual periodicity.

## Reproduction

    python3 04-computation/experiments/eight_rule30_neighbor.py
    python3 -O 04-computation/experiments/eight_rule30_neighbor.py

Both commands use only Python's standard library. The graph proof
is exhaustive. The signed-site verification of (2) at all dyadic
durations 4 through 128 is a separate orientation and edge check.
