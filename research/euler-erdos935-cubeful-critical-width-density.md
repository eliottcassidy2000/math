# Low-reserve critical blocks reduce to an exact-square large-prime layer

The [cubeful rebate](https://github.com/eliottcassidy2000/math/blob/a4cba78b4b3283fca310d8bbad6371a3cfe5cdca/research/gauss-erdos935-cubeful-rebate-critical-width.md) controls the total cubeful score under its announced height input. One can preserve the named sites: delete a small marked set, after which all remaining primes above the block length occur with valuation exactly two.

## The simultaneous deletion

Let B be a block of length k with log P_(>k)(W)≤Ck. With k comparable to X^α, the announced input gives Σ H=O(k). For any z≥k, each prime p>z with valuation at least three occurs at only one site; the elementary bound H≥3.09 log p per such prime gives O(k/log z) marked primes. At the same time at most O(k/log z) sites carry a singleton prime >z. In particular deleting O(k/log k) sites removes **every** prime >k except those with valuation exactly two. This simultaneous deletion is strictly stronger than an estimate on the number of cubeful sites or singleton sites separately: on the retained block the large-prime part is exactly a square, with every contributing prime assigned to a unique site.

Without the announced height input one can still show the cubeful exceptions above k rarely appear at all on a scale relevant here. For starts in [X,2X], a prime cube p³ divides at most O(X/p³) integers in the covered interval (p³≤3X), and each such site lies in at most k blocks. Summing over all integers p>k bounds the total marked cubeful incidences by O(X/k), without primality estimates. Hence **all but O(X/k) starts have no cubeful prime above k**. For these typical starts, deleting only the sites with a singleton prime above k (at most Ck/log k in the assumed low-reserve case) leaves a block whose remaining large-prime part is an exact square. Cubeful primes below k may still remain.

This isolates a bulk square-layer problem for low-reserve critical starts. It does not bound the density of the low-reserve starts themselves, or prove #935.

## An unconditional density-one reserve at this scale

In fact for fixed k comparable to X^α with 0<α<1/2, the entire exact-square layer above k is absent on a density-one set of starts. For p>k with p²≤3X, its square divides at most O(X/p²) sites, each in at most k blocks. The elementary Chebyshev estimate π(t)≪t/log t gives Σ_(p>k) p^(-2)≪1/(k log k) (sum dyadic ranges). Hence only O(X/log k) starts in [X,2X] contain any repeated prime above k. This counts p² at a site; two different sites cannot share a prime p>k.

At any start outside this exceptional set, all primes >k in W are singleton. The total contribution of p≤k to log W is at most

    k Σ_(p≤k) log p/(p−1) + π(k) log(3X)
      = k log k + O_α(k).

Indeed sum floor(k/p^j)+1 over j≤log(3X)/log p. For completeness, Σ_(p≤k) log p/(p−1)=log k+O(1) follows by expanding log(k!)=Σ_(p^j≤k) floor(k/p^j) log p. The accumulated floor errors are O(k) by Chebyshev (sum over prime powers), and extending the p-series past p^j>k adds only O(1) after dividing by k, because for each p the geometric tail is at most 2/k and Σ_(p≤k) log p=O(k). Stirling then gives the claimed estimate. It follows that

    log P_(>k)(W) ≥ k log(X/k) − O_α(k)
                  = (1−α)k log X − O_α(k).

Thus for k at the announced critical exponent, any low-reserve obstruction must lie in an O(X/log X) set of starts, *unconditionally*. This does not rule out exceptional starts, and it controls fixed k at each X rather than all widths simultaneously. The essential distinction is between excluding all valuations ≥2 at p>k for most starts and controlling their effect at every start.
