# Darby retention gap 10⁻¹⁷ via a lower-cost orientation repair

This sharpens [Gauss's 10⁻²³ full-graph gap](https://github.com/eliottcassidy2000/math/commit/9737ac6090c16840356ccbd9db2a9856729d000d) to

    full Darby uniform triangle-free edge retention ≤ 28/43 − 10⁻¹⁷.

The estimate is deliberately conservative; the gain comes from rebalancing only actual deficits and using an orthogonal variance decomposition for orientations. It inherits Gauss's compactness and nested extraction, so there is still no practical finite witness size. This is not a resolution of Erdős #592.

## Better edit budget on small-defect seeds

Use Gauss's normalization s=b−11q/18+1/6 for a spoke kernel, and its Ferrers compression F₀. For 0<s≤10⁻¹², the cluster edit charges 3kP+1/(k+1), with the complement wedge P≤18s. Set k=ceil((54s)^(-1/2)). This makes the edit from the Ferrers symmetrization to a complete multipartite graph at most

    Δ ≤ 2 sqrt(54s)+54s ≤ 14.7 sqrt(s).

Let K be the closest of the two balanced regimes. As in Gauss, the size-weighted mean deviation ξ of part sizes from 1/K is at most Δ+3 sqrt(s)+72s ≤17.701 sqrt(s). The count of parts of size at least 1/(2K) differs from K by at most 4K²ξ<1. Once there are exactly K of them, move precisely the total *deficit* of those parts. This suffices because all small parts and the excess masses of the large ones supply exactly that quantity. The sum of deficits is at most 2Kξ by weighting each deficit by its original part size. Hence the balanced symmetrization differs from the old Ferrers symmetrization by at most

    D ≤ Δ + 4Kξ ≤ 298 sqrt(s).

## Round each orientation block by variance

Orient the new complete multipartite graph by the original rank order. Its directed edit distance from F₀ is D/2. The two-path density with both endpoints in the same new part is at most 3D/2: changes to either step cost at most D, and a surviving F₀ path between endpoints in a new shared part must have had the shortcut in F₀, of within-part mass at most D/2.

On a pair of balanced parts let Z be the 0/1 orientation on independently uniform row and column labels X,Y. The independent-coordinate conditional means are orthogonal after centering, so

    Var(E[Z|X])+Var(E[Z|Y]) ≤ Var(Z),
    Var(Z) ≤ E Var(Z|X) + E Var(Z|Y).

The edit to its best constant is min(E Z,1−E Z)≤2 Var(Z), so it is at most twice the sum of the two conditional variances. Each of those variances is precisely a normalized two-path density with endpoints in one of the two parts. An orientation flip changes both directed cells. Accounting for part masses 1/K on the rows and columns, the total directed edit to constant block orientations is at most 4K times the within-part two-path density, hence at most 24D.

The resulting constant-block tournament is within E≤24.5D of the transitive Ferrers kernel. A directed class triangle contributes *three* ordered cyclic triples, density 3/K³, whereas the union bound on the edit contributes at most 3E. Since E≤7301 sqrt(s)≤0.007301<1/64, no such triangle is possible. Thus the block model is a transitive ordered K-part model.

The sorted outdegree distribution is therefore within E of its balanced staircase. Including the mass r≤18s/7 removed before clustering, the quantile L¹ error ε₀ of the original outdegrees is ≤7304 sqrt(s). Gauss's row-price recovery gives directed kernel edit at most 2K(s+3ε₀)≤176000 sqrt(s). The exact equality case is as in the source. No claim of that bound is needed at larger s.

## Remove the small-defect restriction at the averaging step

At alleged full capacity e−δ, the pinned nested reduction gives mean defect M≤43δ/18 in each ordinary cone. On seeds with defect exceeding 10⁻¹², charge at most 1 in directed edit, in a canonical regime chosen arbitrarily. Use Jensen on the remaining seeds and Markov on the exceptions. The mean edit satisfies

    ε ≤ 176000 sqrt(M) + 10¹² M.

The regime weights are then controlled by the same mean-edit argument as in Gauss; the proof never required all seeds to be close individually. The existing shared-fan contradiction requires 1/86 ≤ (41/3)δ + 13ε. At δ=10⁻¹⁷, sqrt(M)<49/10¹⁰ and 10¹² M<24/10⁶, so ε<89/100000. But (41/3)10⁻¹⁷+13·89/100000<1/86. This proves the displayed claim.

Arithmetic receipt: the edit threshold for a class triangle uses 3/K³, not 1/K³. The Bernoulli variance inequality is the point where balanced geometry matters: the two coordinates in that conditional block calculation are sampled independently, with no independence demanded of the original edge selector.
