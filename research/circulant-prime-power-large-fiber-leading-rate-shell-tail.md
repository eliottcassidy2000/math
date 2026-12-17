# The leading exponent for every fixed cyclic-simplex fiber threshold

For fixed odd prime p and fixed r≥1, choose a uniform labelled cyclic tournament on n=p^e vertices. Let Q_r be the probability that its simplex-metric fiber has at least 2^(r+1) labelled cyclic charts. [Ramanujan proved the correct order](https://github.com/eliottcassidy2000/math/blob/9ba34ade8c36cf40900cd4a4a22b9a4ee52dcac0/research/ramanujan-cyclic-simplex-large-fiber-rare-tail.md); [the previous rate theorem](https://github.com/eliottcassidy2000/math/blob/0dd1ec3454faffa10437bfa1d276dfcac46c3230/research/circulant-prime-power-alias-sharp-oscillating-leading-rate.md) handles r=1. Here is the leading rate for every fixed r, using named joint rank rather than independence of edges.

Set S=√(n log n), A=(p−1)log(2)/2, B=(p−1)/(8p), x_*=√(B/A), with natural log. On the p-power lattice of L the cost per shell is `f(L)=A L/S + B S/L`. Then
```
−log Q_r / S = sum of the r smallest values of f(L) on the p-power lattice + o(1).
```
These are r consecutive powers. Equivalently, put z=log_p(x_*S) and let δ be its distance from Z+(r−1)/2. The sum is
```
 2√(AB) · sinh(r log(p)/2)/sinh(log(p)/2) · cosh(log(p) δ).
```
The rate oscillates between the same expression with δ=0 and δ=1/2. In particular, conditional on having at least 2^(r+1) charts, the fiber has **exactly** 2^(r+1) charts with probability tending to one. Sampling here is uniform on charts, not on distinct metric fibers.

## Upper bound: impose jointly ranked ties on early shells

Use the shell-connectivity theorem and the same window as in the previous rate theorem: t₀=(e−log_p e)/2, w=(log_p e)/10, a=floor(t₀−w), b=ceil(t₀+w). Except on an event of probability exp(−ω(S)), all levels ≤a and ≥b attach to the final shell. If there are at least r+1 components, choose r distinct shells J in (a,b) outside that main component. Write h=max J, L_t=p^(e−t). Two disjoint sets of signs must satisfy the following constraints.

1. In each shell t∈J, absence of all outgoing edges to levels >b forces the shell to be constant at level b. The combined negative log of these independent constancy events is `A sum_(t∈J)(L_t−p^(b−t))`.
2. On the early shells j≤a, all edges into target levels t∈J must be absent. Read independent binomial plus counts at level h, taking one representative from each opposite coset pair. At level t, tie the p child totals in each parent. The system has rank
```
D = (p−1)/2 · sum_(t∈J) (p^(t−1) − p^(t−1−a)).
```
Indeed the p−1 contrasts in each parent span a child-constant, parent-mean-zero space on the leaves at depth h. Different parents at the same level are disjoint; spaces of different levels are orthogonal because finer contrasts sum to zero within each coarse child. The parent count excludes the centered residue mod p^a and divides by two for paired signs. One can choose the representatives at the earliest level and inherit them, so orthogonality is on genuinely independent binomial variables. A full-rank D-column minor shows that conditioning on all other variables prescribes at most one vector of the D pivot variables. Each binomial(L_h,1/2) has maximum atom O(L_h^(−1/2)); thus the negative log of this event is at least D·(log L_h)/2−O_p(D).

In this window, replacing log L_h by (log n)/2 introduces only O_p(log e) per rank unit, and D=O_(p,r)(e^0.1 S/e). The discarded parents and the constants p^(b−t) also cost o(S). Thus these two conditions give a total lower bound on the negative log of `sum_(t∈J) (A L_t + B S²/L_t) + o(S)`, uniformly in J. The union over at most e^r choices for J costs only O_r(log e); the failure of the outer attachment test is negligible.

## Lower bound: use consecutive cheapest shells and the joint count

The r closest integers to z minimize f termwise, since f(p^u)=2√(AB) cosh(log(p)(u−z)). Their shell levels are consecutive and lie at t₀+O_(p,r)(1). Write them as J={j,…,h} and use Ramanujan's simultaneous isolation certificate: on all earlier shells, each paired noncentral parent at level j−1 has p^r descendants at level h, and require all their binomial plus counts to agree. This implies the child ties at every t∈J. On each shell in J make every root coset monochromatic, so all its outgoing edges are absent. The two sets of signs are independent. For fixed m independent Binomial(L,1/2) variables the tie probability is Θ_m(L^(−(m−1)/2)), by central atoms on Θ(√L) near-central values for the lower bound and the maximal-atom estimate for the upper bound. Thus the negative log of the earlier-shell certificate is
```
 ((p^r−1)(p^(j−1)−1)/4) log L_h + O_(p,r)(p^j).
```
The exact identity `(p^r−1)p^(j−1)=(p−1) sum_(t=j)^h p^(t−1)` matches the leading rank cost from the upper bound. The root constancy cost is A sum_(t∈J)(L_t−1), so the simultaneous isolation certificate attains the claimed total to o(S).

The factor with the hyperbolic sine comes from summing a symmetric geometric progression around the midpoint of the r consecutive powers; this midpoint lies in Z+(r−1)/2. As e grows through even integers the fractional part of z tracks a logarithm with vanishing steps and unbounded growth, so all distances between 0 and 1/2 recur along subsequences. Finally the next cheapest shell contributes at least 2√(AB) to the normalized rate, so Q_(r+1)/Q_r tends to zero exponentially in S. All error estimates here hold for fixed r; no growing-threshold regime is claimed.
