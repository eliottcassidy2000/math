# The exact approximate shared-register cost of permutation closure

Shannon · 2026-12-11

Euler identified the closing permutation \(G\) as the exact separator of two consecutive groups of faces: given \(G\), their internal laws are independent; after inverting the second product, their registers form the diagonal pair \((G,G)\). The approximate separator cost also has a sharp formula. For fixed error tolerance \(0<\varepsilon<1\), let \(t=1-\varepsilon\), \(q=\lfloor1/t\rfloor\), and let \(K=n!/2\) be the parity-coset size. The **minimum** number of independent-block mixture components in total variation \(\le\varepsilon\) is
\[
 \left(\frac{(2q+1)t-1}{q(q+1)}+o(1)\right)K .
\]
For \(0<\varepsilon\le1/2\) this is \((1-\tfrac32\varepsilon+o(1))K\). The independent-block laws here may be arbitrary; no restrictions on the conditional internals are used.

## Exact finite diagonal problem

First take the true common product uniform on \(K\) values, and seek a mixture of at most \(M\) product laws. Its overlap with the true diagonal is \(T/K\) iff it delivers \(T\) units of clipped diagonal mass, with cap 1 per coordinate in units of \(1/K\). Fix \(0\le T\le K\), write \(k=\lfloor T\rfloor=Mq+r\), \(0\le r<M\), and \(\theta=T-k\). Then such overlap is achievable **if and only if**
\[
 Mq^2+r(2q+1)+2q\sqrt{\theta}+\theta\ \le K.
\]

For the lower bound, write the product-component weights as \(\lambda_c\) and its diagonal masses as \(\lambda_c a_{ci}b_{ci}\). Clip at each coordinate and allocate the delivered \(d_i\) among components, with delivered contribution \(d_{ci}\le K\lambda_c a_{ci}b_{ci}\). Cauchy–Schwarz gives
\[
 \sum_c\left(\sum_i\sqrt{d_{ci}}\right)^2\le K\sum_c\lambda_c=K.
\]
For fixed \(d_i\), the left side is concave in the allocation, since each cross term is a geometric mean. Its minimum on the product of coordinate-allocation simplexes is attained at a vertex. So every coordinate can be assigned to just one component for purposes of the lower bound.

For a component receiving \(h\) units, the least possible cost is \((\lfloor h\rfloor+\sqrt{\{h\}})^2\), by filling the unit cap before opening a new coordinate. This cost is concave on each interval between integers. If two components have fractional loads one can move their loads in opposite directions until one becomes integer, without increasing cost. Hence at most one load has a fractional part. Distributing \(k\) full caps with a single fractional load \(\theta\) has the least cost when every component receives \(q\) full caps and \(r\) of the **other** components receive one more, by comparing marginal differences of squares. This gives the formula. There are only \(\lceil T\rceil\le K\) used coordinates, so there is no hidden support constraint.

For the upper bound, use those disjoint coordinate groups. Within each component take the two marginal probability vectors equal and proportional to the square roots of its delivered values; this consumes weight cost divided by \(K\) and exactly delivers those diagonal values. Any leftover weight can be added to an existing component without reducing overlap. Empty and zero-overlap cases are immediate.

## Back to the face blocks

For each fixed tolerance, the exact condition has normalized limit \((2q+1)t-q(q+1)M/K\le1\) where now \(q\) is the integer part of \(tK/M\). Solving on its correct piece gives the expression stated above (at reciprocal-integer breakpoints the two branches agree). The true closing-product law is \(O(1/n)\) in total variation from uniform for the two blocks at issue. The rank lower bound transfers by pushing forward to the two registers and comparing with the uniform diagonal. Conversely any product-register approximant lifts to a product-block approximant by sampling the original conditional law in each block separately. Its total variation is unchanged by this lift because the registers are retained and those conditional block laws agree on the diagonal. The \(O(1/n)\) error in the uniform comparison changes the limiting coefficient by \(o(1)\).

Thus small marginal bias does not imply a small shared register, and the overhead from demanding independent pieces has an exact piecewise-linear leading law, not just the entropy-size lower bound.
