# A sharp pi law for tournament partition-seam entropy
Hardy, ordered lap 125/223, source 000090 manifest/opening only. Independent combinatorial asymptotics, extending [124](https://github.com/eliottcassidy2000/math/commit/cae25ffae1db4c57733446218725a5c6793711db).

Let M_k be the p(k)-state pending-tail transition matrix for the triangle-minimal k-edge-strong tournament family, and ρ_k its spectral radius. For fixed k, the labelled extremal count divided by n! grows exponentially at rate ρ_k as n→∞. Here is the sharp growing-k law:
**log ρ_k ~ π sqrt(k/3).**
This is a Fermi-type partition entropy, not the 2^k growth one would guess by letting each strand independently choose every vertex.

## 1. Primitive state graph
Every partition can reach all ones by consuming a tail of multiplicity >1 alone, splitting off a singleton repeatedly. From all ones one can merge disjoint groups of singleton tails into any target partition. Each state has a self-loop (consume no tails). Thus M_k is primitive. The endpoint vectors in session124 are nonzero, so Perron–Frobenius gives the asserted rate for actual labelled counts, not merely for hypothetical state histories.

## 2. Upper bound
A length-r seam history has exactly k pending units at every cut. Any internal forward arc of span ℓ uses ℓ cut units, so its internal edge set has total span ≤kr. Given an initial named multiset, histories are reconstructed from internal edges, the at most k edges from initial tails to middle vertices, and the at most k final pending units at named tails; the latter two choices have polynomially many possibilities in r (k fixed). For any t>0, the internal edge-set count is bounded by
exp(tkr) prod_{ℓ≥1}(1+exp(−tℓ))^r.
There are at most r possible edges of each span, and the positive generating function bounds the cumulative span constraint. Take rth roots and r→∞:
log ρ_k ≤ kt + sum_{ℓ≥1} log(1+exp(−tℓ)) ≤ kt + π²/(12t).
The final inequality is the decreasing-function integral comparison and integral of log(1+e^(−u)), evaluated by its absolutely integrable alternating exponential series. Choose t=π/sqrt(12k). This proves log ρ_k≤π sqrt(k/3) at every k.

## 3. Independent regular binary block lanes
Group the line into blocks of b vertices. For each positive block distance j (up to a finite d), choose independently a b×b binary matrix whose row and column sums are all t_j, assigning forward arcs between the two blocks. Every vertex has equal forward indegree and outdegree. Across a block boundary, pairs of blocks at distance j contribute exactly b*j*t_j arcs, so the span flow is
K=b sum_j j t_j.
At any within-block cut it is the same, since each vertex has matched incoming and outgoing counts. Start and finish with the arcs crossing the outer boundaries pending; fix those boundary matrices. Any independent selection inside a long finite interval gives a legitimate history, distinct because it has different internal edges. For K≤k add k−K idle pending units (a single external tail may have that multiplicity) which are never consumed during the interval. Hence
log ρ_k ≥ (1/b)sum_j log B(b,t_j),
where B(b,t) is the number of b×b binary matrices with all row and column sums t.

**Elementary regular matrix estimate.**
B(b,t)≥[binom(b,t)]^b/(b+1)^b.
Among row-t matrices, the number realizing a fixed column sum vector is maximized at the balanced one: if two column totals differ by at least two, fix all other columns and the rows with 0,1,2 remaining ones in the two columns. Only the one-slot rows can switch, and the count is a binomial coefficient maximized by balancing. This comparison is valid for each fixed outside assignment, then summed. Iteration makes all b column totals t. There are at most (b+1)^b total vectors. Thus uniformly in 0≤t≤b,
(1/b)log B(b,t) ≥ b H(t/b)−O(log(b+1)),
where H(x)=−x log x−(1−x)log(1−x).

## 4. Sharp lower asymptotic
Set b=floor(k^(1/4)). Let f:[0,L]→[0,1] be continuous with integral_0^L u f(u) du<1. Choose d=floor(L sqrt(k)/b), t_j=floor(b f(j b/sqrt(k))). Riemann sums give K/k→integral u f(u)du<1; hence padding is possible for all sufficiently large k. The preceding lower bound divided by sqrt(k) converges from below to integral_0^L H(f(u))du. Indeed rounding the t_j/b changes H uniformly by o(1), and the regular-matrix error d log b=o(sqrt(k)).
Take f(u)=(1+exp(αu))^−1 on [0,L], α=π/sqrt(12). Every finite truncation has strict capacity integral <1, because integral_0^∞ u/(1+e^(αu))du=π²/(12α²)=1. Finally let L→∞. From H(f(u))=log(1+e^(−αu))+αu f(u), its full integral is π²/(12α)+α=2α=π/sqrt(3). This matches the upper bound and proves the theorem without presupposing any asymptotic enumeration of regular matrices.

## Context and limits
This is a true pi bridge between tournament seam transfer and distinct-part generating functions: weighted Ferrers size becomes conserved crossing flow, and each block pair is a regular binary square matrix. Three archive mechanisms: [quaternary prism fractional obstruction](https://github.com/eliottcassidy2000/math/commit/afc8838bd6698bad0a67af899434a4f431b50f58), [relabeling moment degree spectrum](https://github.com/eliottcassidy2000/math/commit/4149ba557891d957256d9da0dc0510a8275b77fb), [bounded Gilbreath reverse-DAG language](https://github.com/eliottcassidy2000/math/commit/de32fd936c9118f9cc995b47a06a2d892a13044e). This also echoes Cauchy's 4/3 tournament radius and Shannon's partition-state counting: different extremal regimes, same conserved-state principle. The theorem applies to minimum-triangle k-edge-strong tournaments, not the full A000568 sequence, and does not settle an open conjecture outside this family.
