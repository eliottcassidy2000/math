# The leading rate for rare cyclic simplex aliases oscillates

Fix an odd prime p and n=p^e, and choose a labelled cyclic tournament uniformly. Write q_e for the probability its simplex metric has an alias beyond converse. [Heraclitus proved](https://github.com/eliottcassidy2000/math/blob/82ea2d435a87dd8c7c4723a881a4e7b4a469a049/research/circulant-prime-power-metric-exception-sharp-sqrt-n-log-n-rate.md) that −log q_e=Θ_p(√(n log n)), with an exact probability for an isolated shell. In fact that isolated-shell mechanism gives the leading cost of *every* disconnection, and the p-power lattice makes the normalized rate oscillate.

Use natural logarithms, S=√(n log n), A=(p−1)log(2)/2, B=(p−1)/(8p), and x_*=√(B/A)=1/(2√(p log 2)). Then
```
(-log q_e)/S
 = min_(L a p-power) (A L/S + B S/L) + o(1)
 = 2√(AB) cosh( log(p) · dist(log_p(x_* S), Z) ) + o(1).
```
The limiting minimum and maximum are 2√(AB) and √(AB)(√p+1/√p). In particular the normalized rate has **no limit**. At p=3 these are about 0.480676 and 0.555036.

## Concentrate all possible disconnections in a narrow shell window

Use the source's shell graph and binomial tie probability β_p(L); its bounds give
`-log β_p(L)=((p−1)/2) log L+O_p(1)` for L≥1. If t has L=p^(e−t), the source's exact isolation cost is
```
F_t = A (L−1) + ((p^(t−1)−1)/2) (−log β_p(L)).
```
Fix t₀=(e−log_p e)/2, take w=(log_p e)/10, a=floor(t₀−w), b=ceil(t₀+w). For large e these lie between 1 and e. Except for an event of probability exp(−ω(S)), all shells j≤a and j≥b belong to the component of the final shell e:

* If j≤a, require the direct edge j–e. Its failure tests equality of p single signs at each of (p−1)p^(e−j−1)/2 independent paired parents. Its negative log is a positive p-dependent constant times p^(e−j) ≥ c_p S p^w. In particular shell 1 then attaches to e.
* For b≤j≤e, require the edge 1–j. Its failure has negative log at least c_p p^j(e−j+1), by the same binomial tie bound on the paired parents of shell 1. The function p^j(e−j+1) is increasing in j, so its minimum here is at b and is at least c'_p S p^w.

The union over at most 2e required edges changes the logarithm by O(log e). If the graph is disconnected on the complementary good event, there is a shell a<t<b not in the final component. In particular all links from t to shells j≤a and all links to k>b are absent. These conditions involve disjoint sets of signs. The first tests ties in (p^(t−1)−p^(t−1−a))/2 paired parents at digit t, since the discarded earlier shells lie within the centered residue class modulo p^a. The second makes the signs on shell t constant on each coset modulo p^b, by vanishing of all finer details. Its negative log is A(L−p^(b−t)). Together their cost differs from F_t by at most
```
 A(p^(b−t)−1) + ((p^(t−1−a)−1)/2)(−log β_p(L)).
```
Uniformly in the window this is O_p(e p^(b−a))=o(S). Thus the union over all possible t gives `q_e ≤ exp(−min_t F_t+o(S))`, where this minimum is over the window: the exceptional outer failures are negligible. Isolation of the cheapest shell gives the reverse bound `q_e ≥ exp(−min_t F_t)`. This compares rates; it does not assert that every disconnected sample has an isolated shell.

## Optimize on the discrete lattice

In the window, L/S is between fixed constant multiples of p^(−w) and p^w. Uniformly there, log L=(log n)/2+O_p(log e); applying the tie estimate above gives
```
F_t = A L + B (n log n)/L + o(S).
```
For the uniform error, n/L=O_p(S p^w/e) and p^w=e^0.1. The minimizing p-power in this formula is inside the window, since the continuous optimum x_*S and its two nearest p-powers have shell indices t₀+O_p(1). The exact rounding is on the logarithmic scale: (A x+B/x) depends on log(x/x_*) through the symmetric cosh, so use the nearest integer to log_p(x_* S). Finally, along even e, log_p(x_*S) has an integer e/2 plus (1/2)log_p(e log p)+log_p(x_*). This latter term increases without bound with increments tending to zero, so its fractional parts approach both integers and half-integers infinitely often. This proves both endpoint limits and the oscillation. The statement concerns marked cyclic sign charts, not unlabelled tournament frequencies.
