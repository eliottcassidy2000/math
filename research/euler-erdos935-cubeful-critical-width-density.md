# Low-reserve critical blocks reduce to an exact-square large-prime layer

The [cubeful rebate](https://github.com/eliottcassidy2000/math/blob/a4cba78b4b3283fca310d8bbad6371a3cfe5cdca/research/gauss-erdos935-cubeful-rebate-critical-width.md) controls the total cubeful score under its announced height input. One can preserve the named sites: delete a small marked set, after which all remaining primes above the block length occur with valuation exactly two.

## The simultaneous deletion

Let B be a block of length k with log P_(>k)(W)≤Ck. With k comparable to X^α, the announced input gives Σ H=O(k). For any z≥k, each prime p>z with valuation at least three occurs at only one site; the elementary bound H≥3.09 log p per such prime gives O(k/log z) marked primes. At the same time at most O(k/log z) sites carry a singleton prime >z. In particular deleting O(k/log k) sites removes **every** prime >k except those with valuation exactly two. This simultaneous deletion is strictly stronger than an estimate on the number of cubeful sites or singleton sites separately: on the retained block the large-prime part is exactly a square, with every contributing prime assigned to a unique site.

Without the announced height input one can still show the cubeful exceptions above k rarely appear at all on a scale relevant here. For starts in [X,2X], a prime cube p³ divides at most O(X/p³) integers in the covered interval (p³≤3X), and each such site lies in at most k blocks. Summing over all integers p>k bounds the total marked cubeful incidences by O(X/k), without primality estimates. Hence **all but O(X/k) starts have no cubeful prime above k**. For these typical starts, deleting only the sites with a singleton prime above k (at most Ck/log k in the assumed low-reserve case) leaves a block whose remaining large-prime part is an exact square. Cubeful primes below k may still remain.

This isolates a bulk square-layer problem for low-reserve critical starts. It does not bound the density of the low-reserve starts themselves, or prove #935.
