# Ternary unicyclic palette inventory: one sign, two transfer matrices

Combine [the unicyclic relation theorem](./euler_erdos151_ternary_degree_twenty_unicyclic_relation_closure_20261212.md), [Shannon's phase inventory](https://github.com/eliottcassidy2000/math/blob/c5b22f9b8c4f847cd50d09ccc2036d2c30f718b2/05-knowledge/results/shannon_erdos151_ternary_palette_phase_matroid_inventory_20261212.md), and [the reflexive hexagon rule](https://github.com/eliottcassidy2000/math/blob/3140382b12bedbc0701ed1fe753551e1e2d8adf4/05-knowledge/results/shannon_erdos151_ternary_hexagon_palette_fourier_glue_20261212.md). For a connected, K4-free, unicyclic direction-triangle system in F3^r with only its triangle-generated relations, the minimum translation index is determined by one sign. In the index-three case, its complete red-budget count reduces to two 2-by-2 transfer matrices, even with arbitrary trees attached.

## The one bit that selects index three or nine

Write the cyclic directions as independent shared representatives e_i and the leaves as e_i+s_i e_(i+1), cyclically, s_i in {+1,-1}. A linear functional nonzero on the directions must have e_i-values epsilon_i=±1 with epsilon_i=s_i epsilon_(i+1), since the sum of two nonzero F3-values vanishes exactly when they are opposite. There is a solution iff the cyclic product of the s_i is +1. An outward attached triangle forces a unique extension of the two new signs after the old sign is fixed. In the balanced case there are exactly two nonzero functionals up to their literal value, differing by a global sign, and so just *one* allowable hyperplane. In the unbalanced case there is no index-three coloring, because an index-three translation subgroup is a hyperplane and cannot contain a selected direction (it would make its pure line triangle monochromatic). Index one is always impossible for a nonempty set. The nine-phase existence theorem thus gives exact minimum translation index nine in the unbalanced case and three in the balanced case. No phase claim on disconnected systems with long cross-relations is needed.

## Weighted transfer in the unique index-three kernel

The six states are the three one-red words and three two-red words. Write 0 and 1 for those two types. The looped hexagon joins opposite types when the one-red phase is contained in the two-red phases. A mixed triple requires its three words to be a clique in this graph, loops allowed. Put z as a counter for 3^(r−1) excess red edges. A doubled state on a direction has weight z, a single state weight one, since each phase of that direction contains 3^(r−1) physical edges. Equivalently to count *doubled triangles* rather than excess red edges, the weight of a two-red state on a direction in q mixed triples is z^(1+2q), by the phase-inventory rule. The same transfer works with either weights.

Rotation of phase labels is transitive on each of the two types. Working inward on an attached incidence tree, every weight message therefore has just two values. If a triangle has a parent state of type a and two child messages f,g, its outgoing value is
`f_a g_a + 2(f_b g_a + f_a g_b + f_b g_b)`
where b is the other type. Indeed it may use the parent state alone or one of its two neighboring states in the hexagon. Multiply such messages and the vertex weight at each direction.

On the cycle let r0,r1 be the resulting vertex weight (with branches) on shared vertex i, and y0,y1 the message on the remaining direction of the triangle to vertex i+1. For u=v this triangle's transfer is y_a+2y_b; adjacent u,v give y0+y1; all other pairs give zero. Thus for a parameter b form
`M_i(b) = [[r0(y0+2y1), b*r0(y0+y1)], [b*r1(y0+y1), r1(y1+2y0)]].`
The total polynomial for index-three palettes is exactly
`tr(product M_i(2)) + 2*tr(product M_i(1)).`
For the proof, choose cyclic order on the one-red and two-red phases so the two off-diagonal adjacency blocks are I+P and I+P^(-1) for a three-cycle P. Fourier on the phase splits into three 2-by-2 blocks. The trivial frequency has off-diagonal factor 2. At each other frequency the two factors are conjugates 1+omega and 1+omega^(-1), of modulus one, and a *single* diagonal change of basis independent of i sets both to 1. Taking the traces proves the integer formula. It counts labeled palettes, not orbits.

## Bare cycles: distribution of the excess-red budget

With no tree attachments, for actual excess-red edges take r0=y0=1 and r1=y1=z. At z=1 the four distinct transfer eigenvalues are 7,−1 and 5,1 (the latter blocks occur twice). At z=0 the exact-one palette count is 3. For a uniformly random index-three palette on a balanced bare ℓ-cycle, let Z be the excess red divided by 3^(r−1). Then
`E Z = ℓ,       Var Z = (9/28)ℓ + O(ℓ²(5/7)^ℓ),`
and (Z−ℓ)/sqrt((9/28)ℓ) converges to the standard Gaussian. Color complement proves the exact mean and centers Z. For the variance and limit, put z=e^t. The dominant block's trace is 1+4e^t+e^(2t), determinant is −e^t(2+3e^t+2e^(2t)); the top root is 7 at t=0. Implicit differentiation gives lambda'(0)=7 and lambda''(0)=37/4, hence (log lambda)''(0)=2/7. The other spectral terms have ratio at most 5/7 at zero, and derivatives up to order two cost at most a quadratic in ℓ. The characteristic function at t=i u/sqrt((9/28)ℓ), centered by ℓ, then converges by Taylor expansion to exp(−u²/2).

For the doubled-triangle budget in the same units, set r1=z^5 and y1=z^3 instead. Its exact mean is 4ℓ and its variance is (36/7)ℓ+O(ℓ²(5/7)^ℓ); the same Gaussian argument applies. In fact on a bare cycle the pair (red excess, doubled triangles) has a one-parameter transfer for each weighting, but their variance scales differ even though each direction still only chooses one of the same six words. For this second weighting T'=24, T''=132, determinant derivatives −56,−484 give lambda'=28, lambda''=148 and the stated variance.

This does not count the index-nine palettes or solve unrestricted #151. It isolates the sign deciding whether the first phase layer exists and gives its entire red-budget polynomial when it does.

### Two-axis second moment

Keep separate variables for the number J of two-red shared directions and the number L of two-red leaf directions on a bare cycle. The same transfer now takes r1=z_1 and y1=z_2, so it is an exact bivariate count. The centered pair divided by sqrt(ℓ) tends to a centered normal with covariance matrix
`[[3/16, -1/16], [-1/16, 29/112]]`.
In direction (a,b), substituting z_1=e^(at), z_2=e^(bt), the dominant trace is 1+2e^(bt)+2e^(at)+e^((a+b)t), and the determinant is −e^(at)(2+3e^(bt)+2e^(2bt)). Differentiating the top eigenvalue gives the log-eigenvalue second derivative (3/16)a²−ab/8+(29/112)b². As before the eigenvalue gap bounds the remainder. This proves the joint limit via its characteristic function and gives Cov(J,L)=−ℓ/16+O(ℓ²(5/7)^ℓ): the two gauges are genuinely anticorrelated.
