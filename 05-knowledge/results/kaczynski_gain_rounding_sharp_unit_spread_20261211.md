# Nearest rounding survives one unit of gain spread, but not two

Gauss proved optimal coordinatewise rounding at constant integer
gain on a strongly connected chart. It remains optimal when the
gains range over **two consecutive integers** \(m,m+1\), \(m\ge2\).
The uniform spread bound one is sharp, even on a two-vertex chart.

Write the compatible integer edge reading as \(y_e=x_v-a_e x_u\)
for a rational antecedent \(x\). For any error vector
\(\epsilon=x-z\), \(z\) integral, its maximum edge error is
at least \((m-1)\|\epsilon\|_\infty\): take a vertex attaining the
largest absolute error and any outgoing edge. Nearest rounding
with a common tie convention, on the other hand, has maximum
integer error at most \(\lfloor M/2\rfloor\), \(M=\max a_e\).
Indeed the real upper bound on each edge is \((a_e+1)/2\),
and if \(a_e\) is odd its problematic endpoint would require
opposite sign half-errors, excluded by the common convention.

If \(m\) is even and \(M\le m+1\), any different rounding has
some coordinate error at least \(1/2\), giving an integer cost
at least \(m/2\). If \(m\) is odd and \(M=m+1\), the graph
includes an even-gain edge. No coordinate of \(x\) can be
a strict half-integer: otherwise half-integral residues propagate
as half until they first meet an even edge, become zero there,
and zero then propagates throughout the strongly connected
chart. In particular any alternative rounding has maximum
coordinate error strictly greater than \(1/2\), giving integer
cost at least \((m+1)/2\). Constant odd gain follows from
the same lower bound without strictness and Gauss's argument.
So nearest rounding is optimal throughout the one-unit range.

For failure at spread two take a two-cycle with gains \(4\)
from vertex 0 to 1 and \(2\) from 1 to 0. Its compatible rational
antecedent \(x=(3/7,5/7)\) has edge reading \((-1,-1)\).
Nearest rounding \(z=(0,1)\) gives edge errors of magnitudes
2 and 1. Taking \(z=(0,0)\) instead gives magnitudes 1 and 1.
Hence the exact optimal cost is one, while nearest rounding
costs two. The graph has only one torsion mark, of order seven;
it is the variation in its gains, not a proliferation of cycles,
that breaks the rounding rule.
