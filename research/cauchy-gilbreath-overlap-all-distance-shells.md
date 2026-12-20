# A finite-discount bound from every overlap distance shell

[Neményi's remote-state bound](https://github.com/eliottcassidy2000/math/blob/39a614ccb731e1b5d19b18ce9508cd96c7bffe8d/research/nemenyi-gilbreath-long-overlap-remote-state-balance-cost.md) charges words with no direct edge to or from the entrance. The same dual setup can charge **every** distance shell. The result is finite-q, needs no reversibility of the walk, and approaches [Erdős's exact palindromic first variation](https://github.com/eliottcassidy2000/math/blob/526780b429d6e33c9948ea1c155d3e1ab579a1cd/research/erdos-gilbreath-overlap-discounted-flow-obstruction.md#exact-first-order-constant-in-the-convex-hull-for-palindromic-starts) with the right coefficient.

Let o be the marked initial overlap word, let D(v) be its shortest undirected distance to word v in the overlap digraph, and let ν be the uniform distribution on overlap words. For the uniform window target U and any normalized geometric occupation P of ratio 0<q<1,
\[
\operatorname{TV}(P,U) \ge
\frac{1-E_ν[q^{D(v)}]}{1+q}
=\frac{1-q}{1+q}\sum_{j\ge0}q^j\Pr_ν(D>j).
\]
It holds for individual tapes and mixtures, hence also for prime tapes with the marked start. The uniform window law has uniform source and destination marginals, as required in the comparison.

## An explicit dual

Assign the vertex potential f(v)=(q^{D(v)}−q)/(1−q); its values on the first three shells are 1,0,−q. Across an edge u→v the distances differ by at most one. Put g=f(u)−q f(v). On a same-shell edge g=(1−q)f(u) lies between −q and 1. If the edge goes one shell inward, then f(u)=q f(v)−q so g=−q. If it goes one shell outward, then g=(1−q²)f(u)+q², which is again in [−q,1] since −q/(1−q)≤f(u)≤1.

The exact discounted flow relation yields E_P[g]=(1−q)f(o); the balanced target gives E_U[g]=(1−q)E_ν[f]. Their difference is 1−E_ν[q^D]. The range bound for g gives the TV inequality. The tail-sum representation follows by adding the geometric sums for each integer distance.

## Why keeping all shells matters

The first nonzero term is the all-bits bound (1−q)(1−1/N)/(1+q), where N is the number of overlap words; the next term is precisely the remote-state bound with the actual remote fraction, not an estimate of that fraction. Shells beyond distance two are additional finite-q obstructions. As q↑1 the lower-bound coefficient tends to E_ν[D]/2. For palindromic entrances that coefficient is known to be attainable by mixtures, but this is not an assertion of finite-q equality or individual-tape sharpness.

For a small example, at one-bit stride, three shared bits and entrance 000, shell counts are (1,2,3,2). The numerator is (7−2q−3q²−2q³)/8 and the coefficient at q↑1 is 7/8. Keeping only the two nearest nonempty shells would give 3/4. The relevant archive analogy is the [split reserved paths ledger](https://github.com/eliottcassidy2000/math/blob/5884f8ea72aa7a3d3f528684228301328ca84fd9/session197/path-polynomials/SPLIT_ENDPOINTS.md): an intermediate state kept through composition can impose a cost that the boundary totals do not reveal.
