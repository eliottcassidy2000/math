# Simultaneous weighted/unweighted strip counts: sharper critical Collatz width
2026-12-27. For first coefficient crossing words in a growing bounded-height strip, if actual terminal descent fails then either a physical state repeats before the crossing or one of the inequalities below fails. Improves the known critical-width sufficient constant for the repeat argument. Does not exclude positive cycles or imply Collatz convergence.

## Setup
β=log₂3, α=1/β, H=H₂(α)=.9499555271883304, γ=1−H=.05004447281166957, d=log₂(α/(1−α))/β. At time i, S_i=β·#odd before i−i. A first multiplicative crossing at k has S_i≥0 for 0≤i<k and S_k=−δ, 0<δ<1. Assume 0≤S_i≤B before the crossing. Set
K=log₂k, w=c K^(1/3) (fixed c>0), assume B≤w,
A=log₂(1/δ), W=Σ_{i<k}2^(−S_i), Y=x+W/3, X=log₂ Y.
The exact affine path formula is T^i(x)=2^(S_i)(x+(1/3)Σ_{t<i,odd}2^(−S_t)). Hence heights are ≤Y2^(S_i). Failure at terminal gives x(2^δ−1)≤W/3, so Y≤C W/δ with absolute C. Also k2^(−w)≤W≤k; under terminal phase δ≥k^(−γ/H)·2^(−a K^(1/3)) for any fixed a, we have K−w−O(1)≤X≤K/H+O(K^(1/3)). The same argument holds for a=0 at the critical phase endpoint.

## Tilted strip count
With iid Bernoulli(α) bits increments U=βb−1 have mean0 and variance β−1. The likelihood of a specific L-bit word with log displacement D is 2^(−HL+dD). Let g=π²(β−1)/(2 ln2)=4.164590604643211. For any fixed ε>0 and w→∞, uniformly in starting position, the probability a length L tilted walk stays in a prescribed interval of width w+1 is ≤C_ε 2^(−(g−ε)L/(w+1)²). To justify: split into blocks ceil(T(w+1)²), use the functional CLT on the unit interval and compactness of initial positions. Brownian killed interval survival is bounded by C exp(−π²(β−1)T/2) via its sine expansion. First choose T large, then w large, then multiply conditional block probabilities; the leftover block costs only a constant. This is the same Brownian constant as in the [small-deviation result of Mallein](https://www.math.univ-toulouse.fr/~bmallein/publications/brwalphaspine.pdf). For unknown initial height in [0,w], partition heights into unit levels; the relative walk in any one level j lies in [-j−1,w−j], one prescribed strip of width w+1. This introduces at most O(w) factor, not an exponential likelihood penalty.

Write q=(g−ε)/(w+1)². We show that no repeated physical state plus failed terminal crossing enforce *both* bounds
(H−q)(X+w) ≥ K−O(log w),
(γ+q)X ≤ A+O(log w).
The second uses actual carry mass, not its rough lower bound k2^(−w).

## 1. Unweighted endpoint-selected bank
Take L=ceil(X+w+2). All physical states before k have size <2^L. Consider N=k−L distinct window starts before k, keeping terminal endpoint outside. D_i=S_(i+L)−S_i∈[-w,w], sum telescopes, |ΣD_i|≤Lw. If G starts have D_i≥−1 then ΣD_i≤(w+1)G−N, so G≥(N−Lw)/(w+1)≫k/w. Here L=O(K), w=O(K^(1/3)). If physical states do not repeat, these G length-L parity words must be distinct: a parity cylinder is a single residue modulo 2^L and all the starting states are <2^L. For every one of these words likelihood ≥2^(−HL−d) under the tilt. Union over initial unit levels and the strip survival bound yields G≤C(w+1)2^((H−q)L). Taking logs gives the first inequality. This is the endpoint-selection improvement over charging the full tilted likelihood excursion.

## 2. Carry-weighted bank at adaptive lengths
Let J=floor w+1 and for each level j=0,...,J−1 choose L_j=ceil(X+j+2). A start with S_i∈[j,j+1) has actual height <2^L_j. Exclude starts whose windows would reach or exceed the terminal time k; at most O(K) total starts, and each has weight w_i=2^(−S_i)≤1. Their discarded weight is o(W) because W≥k2^(−w). 
Call a remaining start bad if w_(i+L_j)>4J w_i. An endpoint receives at most J preimages (one per possible length). Consequently bad weight ≤(1/(4J))Σ_bad w_(i+L_j)≤W/4. Good mass ≥W/2. Every good word has displacement D_i≥−log₂(4J), and thus tilted likelihood at least (4J)^(−d)2^(−H L_j).
For fixed j any two distinct physical starts with equal chosen words would be equal mod2^L_j and below2^L_j, a forbidden repeat. Their relative strip width is w+1. Therefore their count N_j≤C_ε J^d 2^((H−q)L_j).
Sum WEIGHTS not counts:
W/2≤Σ_j 2^(−j) N_j ≤ C_ε J^d 2^((H−q)X) Σ_{j≥0}2^(−(γ+q)j).
The geometric sum is bounded uniformly, since γ>0. Taking logs gives log₂ W≤(H−q)X+O(log w). Combine with Y≤C W/δ to obtain the second inequality. The variable height bank has no O(w) loss.

## 3. Squeeze on one literal height
The two inequalities give
A ≥ (γ+q)/(H−q) K − (γ+q)w − O(log w).
Subtract the critical terminal exponent γ/H K:
A−γ K/H ≥ q K/[H(H−q)] −(γ+q)w−O(log w).
Hence at phase A≤γ/H K+a K^(1/3), a no-repeat failed crossing would require
a ≥ (g−ε)/(H² c²)−γ c−o(1).
Let ε shrink after fixing a strict inequality. Thus the result holds whenever
a < g/(H² c²)−γ c.
In particular at a=0, **every c< [g/(H²γ)]^(1/3)=4.51789932959662...** forces a physical repeat before the crossing, assuming terminal failure. Previous unweighted endpoint selection alone allowed (g/H²)^(1/3)=1.66490167035; the weighted-only estimate using W≥k2^−B allowed (g/(Hγ))^(1/3)=4.44124066323. Combining rather than selecting those counts yields the stronger constant. For example c=4 gives an additional terminal small-deficit factor exp₂(−a (log₂ k)^(1/3)) with any a<g/(16H²)−4γ≈.08825. These are sufficient constants, not asserted optimal for the repeat problem.

No repeated state argument alone can exclude positive cycles. Since the first repeat lies before the multiplicative crossing, a failed crossing in this sector must have entered a positive cycle; no nonrepeating positive trajectory can supply it. The stronger all-order one-cut actual descent theorem uses a short-cycle minimum argument because mechanical factor complexity is linear; the current strip bound does not guarantee a sufficiently short repeat.

## Archive lenses
- [Near-floor ballot carry ceiling](https://github.com/eliottcassidy2000/math/commit/647737ccbdcc6d8757c8ba7e2dfc9408302686b4) and [confined orbit occupancy](https://github.com/eliottcassidy2000/abstract-structures/commit/a9464945f215148c7d14537e8e67c369e97008c8): count low height windows without ignoring affine carry.
- [Bounded normalized carry](https://github.com/eliottcassidy2000/abstract-structures/commit/8e085588f6e9ae1ec64e01328bd5ceb23857df02), [true reserve gate translation](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d): affine carry forces a weighted occupancy constraint, not only an upper height ceiling.
- [Critical fixed-count terminal bridge](https://github.com/eliottcassidy2000/math/commit/2c604e195a7ffc3f1e8b2421abe08932f97389f2): bounded strip is a rare conditioned word family distinct from the unguarded bridge.
- [All-order one-cut actual descent](https://github.com/eliottcassidy2000/math/commit/cc546c80f5365e651d347cfeb59ae551a97ae378): literal repeat/short cycle distinction. 
- [First-termination currents](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e) and [Green boundary kernels](https://github.com/eliottcassidy2000/each-problem/commit/fec2d08f6c0adf6c878aa7fec3479886abac21f2): common boundary weights should be charged in a single count.

Open: optimal critical-width constant, controlling cycles or proving that arbitrary positive orbits supply appropriate first crossings. Gilbreath and ordinary Collatz remain open.
