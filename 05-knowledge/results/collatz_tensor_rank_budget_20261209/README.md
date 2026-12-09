# Tensor parity, binary transition rank, and the all-time Collatz budget

2026-12-09. This extends the [finite-address debt bound](../collatz_finite_addresses_recurrence_20261209/README.md) and [affine survivor cones](../collatz_affine_height_survivor_cones_20261209/README.md). It does not prove descent for every positive integer. [Garcia–Tal](https://matwbn.icm.edu.pl/ksiazki/aa/aa90/aa9033.pdf) already proved zero Banach density for individual orbits and their proof includes a power-saving interval estimate. [Nikzad–Frinkle–Bagherzadeh](https://hexagonmath.org/2611.00033v1) give explicit uniform reciprocal and residue bounds. The argument here is a simple rank/compression route with an entropy exponent, a square-root logarithmic factor, and a form covering any forward-invariant set on which the map is injective. No priority is claimed for reciprocal summability or slope escape.

## 1. Binary matrices reveal the relevant constraint

Let T be the shortcut map, n/2 or (3n+1)/2. The matrix of T^k on a finite input set and its image has exactly one 1 in each row. Its rank over any field is the number of occupied columns. Boolean matrix multiplication gives the same support as actual function composition. One can embed the matrix in a square matrix by keeping a large enough finite union of addresses for the calculation. A tournament matrix cannot generally represent this function natively: it must assign exactly one arc to every distinct pair, whereas a functional matrix requires only one exit from each row and may have a loop. Any tournament completion would have to mark which arcs were genuine transitions.

Take a forward-invariant set S of positive integers on which T is injective, for example one divergent orbit or the set of all periodic points. All T^k rows indexed by S use distinct columns, and all columns have addresses in S. Thus the restriction's rank counts actual starting integers as well as actual endpoints. This use of injectivity is indispensable.

On a complete dyadic input interval of length 2^k, the parity words of length k give a bijection, by the Terras–Everett/[Bernstein–Lagarias coding](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13). The tensor count of words of weight s is the x^s coefficient of (1+x)^k. The real image of an input with s odd steps is 3^s x/2^k+B with 0≤B≤(3/2)^s−1. This intercept bound is true for every order: odd steps build the upper envelope and even steps only shrink a nonnegative intercept.

## 2. Uniform rank compression

Set α=log(2)/log(3), and γ=−αlog₂α−(1−α)log₂(1−α)=0.949955527… . On [1,2^k], all weights s with 3^s≤2^{k−2} land in [1,2^{k−1}]. All other weights altogether have at most B_k rows, where B_k≪2^{γk}/√(k+1): the first term of the binomial tail has s=αk+O(1) and the tails decrease geometrically uniformly for large k. If F_S(k)=|S∩[1,2^k]|, injectivity therefore gives F_S(k)≤F_S(k−1)+B_k. Summing yields
\[
 |S\cap[1,X]|\ll X^\gamma/\sqrt{\log(2X)}.
\]
No probabilistic independence of the odd bits along S is assumed. The binomial count was taken over the *entire* input interval and only restricts S from above.

The same bound is uniform for translated intervals. Write G_S(k)=sup_a |S∩[a,a+2^k)| over positive integer a. For a fixed weight s the image lies in an interval of width <2·3^s because the input width is 2^k and the intercept is uniformly bounded. Thus that weight class contributes at most G_S(ℓ_s), where ℓ_s=ceil(2+s log₂3); the extra width covers rounding of endpoints. Fix c=10 and retain weights s≤floor(α(k−c)); the other weights contribute at most B'_k≪_c 2^{γk}/√(k+1). The retained ℓ_s≤k−c+3<k. Put f(k)=2^{γk}/√(k+1). For ℓ_s≥k/2, the sum of f(ℓ_s)/f(k) is at most √2·2^{γ(3−c)}/(1−3^{-γ}), using ℓ_s≤s log₂3+3; this is <1/2. The remaining at most k+1 terms contribute O(k^{3/2}2^{-γk/2}). Thus for all sufficiently large k the retained coefficient sum is below 3/4. Strong induction on k, increasing the uniform constant for the finitely many base cases and B'_k, proves G_S(k)≪f(k). This refinement is not needed for the global debt calculation but makes the matrix statement independent of the interval's location.

## 3. Power-saving total +1 budget and a zero-debt reduction

For a nonperiodic positive orbit all values are distinct; for a cycle count each value once. For any X≥2, the preceding estimate, summed on dyadic shells, gives
\[
 \sum_{y\in S,\ y\ge X}\frac{1}{y}\ll
      \frac{X^{-(1-\gamma)}}{\sqrt{\log(2X)}} .
\]
In particular any nonperiodic survivor starting at x whose orbit stays ≥x has entire accumulated logarithmic +1 debt at most the right side (times 1/3), by log(1+1/(3y))≤1/(3y). The same estimate holds for one period of a cycle above its minimum, not for infinitely many laps. This improves the previous logarithmic-in-time budget: the loss is bounded independently of time and tends to zero with the minimum height. It does not force an orbit to use a contracting word.

There is an exact consequence for divergence, separable from the cycle problem. Let S_j=o_j log3−j log2. For a divergent orbit T^j(x)→∞ since positive values are distinct. The sum of logarithmic corrections converges by the rank estimate, so the exact multiplicative formula forces S_j→+∞. Choose any sufficiently late future minimum of S_j (there is a minimum on each suffix). Starting there, **every** parity prefix has nonnegative slope discrepancy. Conversely, a positive integer with all slopes ≥1 can never descend below the starting value and cannot eventually be periodic: a real positive cycle necessarily has slope <1 on each full period, since its nonzero positive intercept fixes a positive point. Thus divergence exists iff a positive integer lies in the *pure coefficient-survivor tree* (o_j≥αj for every j), with no affine cap required. This does not show such an integer exists or is impossible. The full proof still needs to exclude those finite binary addresses and separately rule out nontrivial positive cycles.

Replay checks the half-interval compression on 32,766 input rows, and the fixed-weight destination clusters on 540 translated-interval slices. The proof is independent of the finite runs.
