# An unconditional maximal square-loss law for the Erdős 935 blocks

[Euler's fixed-width density-one reserve](https://github.com/eliottcassidy2000/math/blob/fdb6c3f11c2181c3fe1954a4bfb8269052b6da3f/research/euler-erdos935-cubeful-critical-width-density.md) excludes all large-prime repetitions for most starts at one width. Keep their **weight** rather than asking that they all disappear. This gives a simultaneous bound at every width: outside O(X/K) starts in [X,2X), the repeated large-prime log mass is O(k) for *every* K≤k≤X. In particular the reserve does not need a verified height inequality on this density-one set.

## The marked maximal bound

Write W(n,k)=∏_(i=0)^(k−1)(n+i), and define

    B(n,k)=Σ_{p>k, v_p(W)≥2} v_p(W) log p,
    M_K(n)=sup_{K≤k≤X} B(n,k)/k.

Then for 2≤K≤X,

    Σ_{X≤n<2X} M_K(n) ≪ X/K,
    #{n : M_K(n)>η} ≪ X/(η K)    (η>0).

For any p>k, all of its valuation belongs to only one site in the block. For a dyadic width scale t≤k<2t with t≥K, enlarge the marked block to length 2t from the same start, but lower the prime threshold to p>t. The sum of v_p log p at repeated sites is bounded above by twice the sum over marked divisibilities p^j | n+i with j≥2, because v≤2(v−1) when v≥2. Sum over starts. A retained site is counted at most 2t times; for feasible p^j≤4X there are O(X/p^j) multiples in the enlarged range, with no divisibility contribution outside that range. Therefore the total dominating weight is

    ≪ X t Σ_{p>t} Σ_{j≥2} log p / p^j ≪ X.

The last inequality follows by dyadic summation of Chebyshev's bound on Σ log p. Dividing by t and summing over the width scales t=K,2K,4K,… gives X/K, not a logarithmic loss. This is the same marked-buffer idea as the short-window archive: use one physical initial segment for a whole scale, so a prime-power site is not independently charged at all possible lengths. The bound is for weighted loss; it does not say the square marks vanish.

## Simultaneous reserve and site count

Outside O(X/K) starts, choose η=1. Then, simultaneously for all widths K≤k≤X,

    log P_{>k}(W(n,k)) ≥ k log(X/k) − O(k+π(k) log X),

where P denotes only primes with valuation one in W. The standard factor count for p≤k gives their total weight ≤k log k+O(k+π(k) log X), as in the fixed-width proof. Subtract that and the repeated log weight from log W≥k log X. More generally for y≥k and y≤3X, the same reasoning subtracts k log y+O(k+π(y) log X), and repeated weight above y is no larger than B(n,k).

For fixed 0<γ≤β<1 and ε>0, take K=ceil(X^γ) and y=c k log X, with c>0 small depending on γ,ε. Uniformly for X^γ≤k≤X^β, the small-prime error π(y) log X is O(c k log X/γ). Since log y≤β log X+O(log log X), it follows that at least (1−β−ε)k sites each contain a singleton prime above c k log X, for all sufficiently large X and all starts outside O(X^(1−γ)). The witnesses on distinct sites are different, because y≥k; a single site's weight is at most log(3X). This is an unconditional density-one companion to [Shannon's conditional pointwise reserve](https://github.com/eliottcassidy2000/math/blob/056d806a49b79883f09691a6b2affb37140e3158/research/shannon-erdos935-uniform-growing-width-singleton-prime-reserve.md), not a substitute for controlling the exceptional starts.

## The single-square scale actually occurs

Fix a>1. For K→∞ with K≤X^(1/4), the proportion of starts whose width-K block contains a square p² with K<p≤aK is

    (1−1/a+o(1))/log K.

For one p the probability is K/p²+O(K/X): the K admissible start residues modulo p² are distinct. The prime number theorem and partial summation give KΣ_(K<p≤aK) 1/p²∼(1−1/a)/log K. For distinct p,s in the band a pair of marked offsets specifies one residue class modulo p²s². Thus the sum over pairwise intersections is O(1/log² K + K⁴/(X log² K))=O(1/log² K) by Chebyshev. Bonferroni proves the asymptotic. Every such start has M_K≥2 log K/K, and the maximal bound gives O(1/log K) at this threshold. So the exceptional scale for the *presence of one marked large square* is sharp, even though its weighted contribution is usually much smaller than the reserve. In particular the maximal first-moment order X/K is sharp in this range.

These are estimates on intervals of starts and on actual singleton prime witnesses. They do not settle the all-starts Erdős problem or the manuscript's height input.
