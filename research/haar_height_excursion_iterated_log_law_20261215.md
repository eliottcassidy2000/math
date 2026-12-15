# The longest Haar height excursion: an iterated-log law

**Proved as a corollary of p-adic Khintchine in the Haar model.** Fix a prime p and 0<ε<p^(−1/4). Draw c uniformly in Z_p once and keep it fixed. Define Λ_t(c)={(x,y) in Z² : x+cy=0 mod p^t}, and call a depth t bad when its shortest nonzero vector has Euclidean length at most ε p^(t/2). Let M(N) be the longest interval of consecutive bad depths contained in [0,N], or zero. Almost surely,

    limsup [M(N) − 2 log_p N] / [2 log_p log N] = 1.

The inner log is natural; changing its base changes only a bounded additive term. In particular limsup M(N)/log_p N=2. This strengthens the already known recurrence of arbitrarily long runs by finding a sharp upper envelope. It is not a frequency law, and it says nothing pointwise about the slope log(-5)/log(-2).

## From the integer line to the exact run

Use the primitive direction of Euler's gallery, as in [Kaczynski's fixed-slope benchmark](https://github.com/eliottcassidy2000/absolute-shtuka/blob/742225eb410424c4c2472d7129c455f69fd4968a/notes/haar-slope-law-for-expensive-height-excursions.md). For a primitive w=(x,y) modulo overall sign, put H=max(|x|,|y|), a=v_p(x+cy) and E=a−2 log_p H. Exclude rational c, a countable null set. The least line representative in Λ_t is p^max(t−a,0)w. In particular, a line with p|y has a=0 and never contributes. A contributing line gives precisely the integer interval centered at a of radius floor(a−2 log_p(||w||/ε)); a negative radius means no interval. This uses ε<1 and ||w||≥1, so there is no clipping at 0. Distinct lines cannot meet or be adjacent: two short vectors at adjacent depths are in the earlier lattice of index p^t, while their determinant is bounded by ε²sqrt(p) p^t < p^t. Thus the full length is

    R = 2E + O_ε(1)

whenever its run is nonempty. The O(1) also absorbs replacing Euclidean height by H. All arithmetic estimates below deal with lines, not multiply-counted points on one line.

## The scalar metric input

Let F_γ(H)=log_p log H+γ log_p loglog H, on sufficiently large heights. For γ>1, the inequality E>F_γ(H) occurs only finitely often almost surely. Indeed there are at most 8H integer pairs on the max-norm shell at H. For each primitive pair with p∤y the required c lies in a single ball of Haar measure ≤H^(-2)/(log H (loglog H)^γ), up to an immaterial constant. The resulting shell sum converges; apply Borel–Cantelli.

For γ≤1, the inequality holds infinitely often almost surely. In Theorem 2.1 of [Beresnevich–Levesley–Ward, Simultaneous p-adic Diophantine approximation](https://doi.org/10.1017/S0305004122000470), take n=1 and the eventually decreasing function ψ(q)=q^(-2)/(log q (loglog q)^γ) (extend monotonically over the finite initial range). Then Σqψ(q) diverges, giving infinitely many reduced a'/q with |a'|≤q and |c−a'/q|_p<ψ(q). At large q, p cannot divide the reduced denominator, since c∈Z_p and ψ(q)<1. Hence w=(-a',q) has height H=q and its linear-form valuation is exactly that of the approximation error. Neither direction uses independence of depths.

## Pass back to prefix time

Apply both sides to a countable sequence of γ decreasing to 1 from above, and apply divergence at γ=1. For an unbounded sequence of full runs, heights go to infinity: finitely many small lines have finite valuations. Every large nonempty run has center a=2 log_p H+O(loglog H), by nonemptiness below and convergence with γ=2 above. Its left and right ends both differ from a by O(log a). Thus for any prefix that meets such a run, a≤N+O(log(N+2)); for the prefix ending at its right endpoint, N=a+O(log a). In either situation used for the bound, F_γ(H)≤log_p N+γ log_p log N+O(1); at right endpoints there is equality up to O(1). The upper estimate for R therefore bounds every truncated run in the prefix, apart from finitely many bounded ones. The divergence at γ=1 supplies the matching lower estimate at infinitely many full-run right endpoints. This proves the displayed limsup.

## Archive inheritance and finite control

[Marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) and [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) separate the visible residue prefix from the primitive lift. The older [Rule 30 traveling-wave calculation](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-traveling-wave-short-lattice.md) uses a short lattice direction to compress a word, with the characteristic line as a hostile example. Here the same kind of certificate instead makes the height cost large; its valuation gives the whole persistence interval. As in the [Catalan wall-period lattice](https://github.com/eliottcassidy2000/math/blob/main/research/erdos600-wall-period-recession-lattice.md), the lattice must be combined with the actual geometric window; the projected congruence alone does not read duration.

Finite exact check, ε=1/2: for (p,T)=(2,9),(3,7),(5,5), enumerate all c mod p^T and depths 0..T. On one side scan y=1..floor(p^(t/2)/2), choose x nearest zero in −cy mod p^t, and check 4(x²+y²)≤p^t. A horizontal nonzero vector is too long. On the other side enumerate primitive y>0 with 4||w||²≤p^T and p∤y; compute its valuation truncated at T and mark the depths satisfying 4||w||² p^(2max(t−a,0))≤p^t. The tests agreed at all 41,366 slope-depth pairs: 8,295 bad depths, 5,358 observed starts, and no adjacent change of marked line. The finite check is not evidence for the almost-sure step; that comes from the cited theorem.

**Transfer boundary.** This is a calibration for determinant-height gluing, not an absolute-shtuka construction. On the Gilbreath side finite Rule 90 parity or residue-prefix coherence likewise does not identify the integer carry lift. A corresponding duration law would first need a marked family of actual prime-gap lifts with a proved packing/divergence estimate; randomizing their slopes or their bits does not supply it.
