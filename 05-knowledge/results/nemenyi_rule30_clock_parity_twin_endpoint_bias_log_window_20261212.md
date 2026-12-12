# Rule 30 clock parity is jointly nearly fair up to almost log₂ m updates

[Ramanujan's multistep law](https://github.com/eliottcassidy2000/math/blob/e3112b5100c916ef5f21993dbe0f56e0e7b7abef/05-knowledge/results/ramanujan_rule30_tetrahedral_clock_multistep_survival_20261212.md) proves an approximately fair odd-parity survival law up to \((1/2-\epsilon)\log_2 m\) updates. The same parity comparison works up to \((1-\epsilon)\log_2 m\) and, more precisely, up to
\[
t\le \log_2 m-2\log_2\log_2 m-3
\]
for all sufficiently large m. This improves the sufficient analysis window, not a claim of sharp failure above it. The key change is to read two endpoints and exploit the exact probability that they interact, rather than retaining a maximal monomial's entire support.

For m cyclic sites let \(P_s\) be the XOR of the row at time s, with fair independent bits at time zero. If \(m\ge4t\ge4\), the explicit relative probability error for **each** vector \(v\in\{0,1\}^{t+1}\) is
\[
\left|2^{t+1}\Pr[(P_0,\ldots,P_t)=v]-1\right|
\le \sum_{s=1}^{t}2^s(1-2^{-s})^{\lfloor m/(4s)\rfloor}
\le (2^{t+1}-2)(1-2^{-t})^{\lfloor m/(4t)\rfloor}.
\]
In the dyadic clock problem, condition on \(P_0=1\). The chance of remaining admissible all t updates is \(2^{-t}(1+o(1))\) in either stated window. An odd dyadic word has full cyclic period, so passing from words to initial clock classes does not change the fraction.

## The exact mixed derivative

Use Rule 30 in the form \(X^{(j+1)}_i=X^{(j)}_{i-1}\oplus(X^{(j)}_i\lor X^{(j)}_{i+1})\). For the time-s bit at the origin, its derivative with respect to the rightmost input x_s is
\[
\prod_{j=0}^{s-1}(1+X^{(j)}_{s-j-1})
\]
over F₂. There is only one path from x_s to this output, the extreme right boundary of its causal cone. A gate on that path transmits an input flip if and only if its center predecessor is zero; none of those center predecessors depends on x_s.

The last center factor has leftmost input x_{−s+1}. By left permutativity that variable occurs exactly linearly with coefficient one, in that factor alone. Thus the mixed Boolean derivative in \((x_{-s+1},x_s)\) is exactly
\[
Q_s=\prod_{j=0}^{s-2}(1+X^{(j)}_{s-j-1}).
\]
The factors have respective leftmost initial inputs \(s-1-2j\), distinct and strictly decreasing. Each is affine with coefficient one in its own leftmost input and depends on no earlier input. By the triangular change of variables (exposing them from right to left), their bits are independent fair bits. Therefore \(\Pr[Q_s=1]=2^{-(s-1)}\) exactly, including \(s=1\) with the empty product. This event is determined inside the interval between the two selected endpoints and does not depend on either endpoint.

## Separate endpoint reads on the circle

For a nontrivial parity character whose latest selected row is s≥1, the same mixed derivative holds on the endpoint pair. Every nonlinear term of a time-j bit has span at most \(2j-1\) because its far-left input occurs only linearly. With \(m\ge4s\), the marked directed arc of length \(2s-1\) is strictly shorter than the other arc between the endpoints; the only time-s nonlinear source window covering both as nonlinear inputs is the marked one. Earlier rows cannot contribute. This is an exact derivative assertion, not just the existence of a maximal-span monomial.

Place \(k=\lfloor m/(4s)\rfloor\) copies of these intervals on the ring at spacing \(4s\), and expose all bits except the two endpoints of each interval. No term involves endpoints from two copies, since those endpoints are separated by more than the maximal nonlinear span. The conditional character thus factors across the endpoint pairs. Whenever its mixed derivative at a pair is one, the remaining two-bit function is \(xy+ax+by+c\), whose signed average has absolute value exactly 1/2. Otherwise the absolute value is at most one. The active events \(Q_s=1\) are independent over the disjoint exposed interiors. Averaging the product yields \((1-2^{-s})^k\). Time-zero alone has zero bias. Summing by latest nonzero Fourier index proves the bound.

For the sharper stated window, \(m/(4t2^t)\ge2(\log_2 m)^2/t\ge2\log_2 m\) by its defining inequality (rounding the block count loses at most one). This beats the Fourier factor \(2^{t+1}\) and proves uniform relative convergence. No inference is made about one-seed center-column behavior or later times.

## Replay

Literal truth tables checked all 87,381 assignments to the interiors of the endpoint pairs at \(s=1,\ldots,9\), obtaining active counts \(1,2,4,\ldots,256\). In 1,440 additional cyclic comparisons, varied all four endpoint settings, evolved the actual ring and checked that the latest-row parity character's mixed derivative equaled the local cone's derivative. The Boolean argument works at every s in the stated range; the replay is not used to extrapolate.
