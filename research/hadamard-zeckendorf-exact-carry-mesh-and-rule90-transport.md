# Quantitative Zeckendorf carry mesh, with collision-free transports

Continuation of the [dyadic sandwich and Ferrers carry board](hadamard-ferrers-dyadic-sandwich-carry-staircase.md). Compare the [guarded tournament cube](../05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md), [Rule 90 separated orders](gilbreath-rule90-separated-orders.md), and the [all-depth marked spacetime transport](hadamard-rule90-retag-spacetime-transport.md). Here the quadratic irrational is a rotation phase, not a statement about the distribution of consecutive primes.

## 1. Exact minimum cut spacing at every depth

Put α=(√5−1)/2, E=B(u)−αu, where B(u)=floor(α(u+1)). The address is x=E−(α−1) in (0,1); layer j consists of the cuts at which floor(α−2^j E) changes. Equivalently they are 2^j equally spaced points on the circle at which 2^j E=α mod 1. Let δ_k be the minimum interval length after superposing layers j=1,...,k, including the endpoints of E∈(α−1,α). Then

```
δ_k = 2^(−k) min_{1≤d≤k} ||(2^d−1)α||  > 1/(3·4^k),
```

where || || is distance to the nearest integer.

Indeed comparing grids at j and i<j gives differences with numerator (2^(j−i)−1)α minus an integer, divided by 2^j. Comparing a cut with an endpoint gives the same relation with i=0, since each endpoint is α modulo one. Same-layer gaps are 2^(−j). Conversely for d<k choose a cut from layer k−d in the middle half of the unit interval; such a cut exists since the spacing is at most 1/2. Its nearest point of layer k on the circle is inside the unit interval and attains the lower bound for d. For d=k take the closer of the endpoint gaps of layer k. Taking the smallest pair distance gives the minimum chamber width. The quadratic norm of qα−a is a nonzero integer for integers q>0,a; for the nearest a the conjugate magnitude is bounded by √5 q+1/2<3q. Thus ||qα||>1/(3q).

The formula separates a genuinely proved bound from the stronger task of controlling close returns of doubling to α. Using 300-bit rational enclosures for α, the running minimum for d≤128 changes at 1, 2, 6, 20, 46, 101. This finite list is not a claim about the later return records.

## 2. An explicit growing-wheel theorem

For any modulus M≥1 and residue r, every depth-k chamber has a representative u≡r mod M with 1≤u≤M+9M²/δ_k<M+27M²4^k. In particular a wheel of modulus M≤2^k can grow with the light-cone size L=2^k and every chamber on every surviving congruence class is hit by O(L^4).

To prove it, E(u)=α−{α(u+1)} is a rotation with increment Mα (up to sign) on this progression. Choose the first convergent denominator q≥3/δ_k of the increment. Its preceding denominator q' satisfies ||q'Mα||<1/q and the norm bound gives ||q'Mα||>1/(3Mq'), so q<3M q'<9M/δ_k. The first q iterates of a rotation of slope Mα lie within circular distance <1/q of the rational q-grid given by that convergent. Each point of the circle is therefore within <3/(2q) of such an iterate, so the midpoint of every chamber is hit to within half its width. Use a representative r∈[1,M]. This is unconditional and uniform over the initial phase, but does not make that representative prime, or estimate simultaneous prime-form counts.

## 3. Exact tournament and cellular transport, with the lost datum specified

Order all the named cuts and take a fixed transitive tournament on them. Insert a marked vertex at the location of the moving phase. Its arrows to the cut vertices form a thermometer word 111…100…0 (choose the convention that earlier ranks point to the mark). Moving to the next chamber reverses exactly one arrow, and deleting the vertices from a new layer is exactly the old address projection. All unmarked tournaments here are transitive and isomorphic. The construction is a path in the *marked* flip graph, not a new unmarked Hamiltonian-path count.

Over F₂ the one-sided Rule 90 update Δ=1+S takes the adjacent XOR of a thermometer word. Include fixed endpoint values 1 and 0: the answer is a one-hot chamber label. After k steps with k a power of 2, Δ^k=1+S^k. On any regularly spaced subgrid, Δ^(2^r) commutes with sampling up to one coarse update. More precisely for sampling at strictly increasing positions f(i), equality between the sampled fine update and the coarse update for *every* word holds iff f(i+1)=f(i)+2^r; compare the two named input coordinates. The merged Zeckendorf grid is not regularly nested: passing from layer 1 to layers 1+2 inserts 1,2,1 new cuts in the three old chambers, in order. So forcing a uniform Rule 90 time step after merging loses the alignment.

The repair is exact and handles all refinement levels, including those with zero insertions. For arbitrary f use the consecutive block of fine edge values:
```
x[f(i)] XOR x[f(i+1)] = XOR_{f(i)≤j<f(i+1)} (x[j] XOR x[j+1]).
```
This contraction composes under nested refinement because the blocks partition. In integer differences the same identity is telescoping; if magnitudes are desired, retain the signed sum or the positive and negative subtotals until after gluing. Specifically the sum of magnitudes exceeds the magnitude of the net change by 2 min(P,N). Neither the parity nor the unsigned total by itself retains that cancellation.

## 4. What transfers to Gilbreath

Gilbreath's absolute difference update reduces to this binary update modulo 2 (Rule 90 in sheared coordinates). For a gap row with leading 1 and even tail, write the tail as twice an integer row. Its first entry at each subsequent depth is the single nonnegative half-gap read b relevant to the left edge: the next edge is |1−2b| while the current edge is 1. The exact condition is b∈{0,1}. Parity-only strips cannot distinguish b=0 from b=2. Even two prime-valued prefixes with the same parities, (2,3,5,7) and (2,3,5,11), give respective gap rows (1,2,2) and (1,2,6), and the latter produces a leading 3 at the third difference, whereas the former gives 1. The second prefix skips 7 and does not contradict Gilbreath.

What can be transferred is the *marked projection with a signed cancellation record*, together with an explicit cutoff for synthetic phase and wheel coverage. For a prime proof one still needs a bound on the depth-by-depth integer half-gap at that same marked wall; representability in every carry chamber is not such a bound.