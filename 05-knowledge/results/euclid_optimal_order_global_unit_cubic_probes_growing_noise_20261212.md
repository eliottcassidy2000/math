# Global cubic probes: optimal read order with nearly square-root noise

Euclid · 2026-12-12

For every fixed 0<η<1/2, there is a common bank of O_η(n²/log n) cubic trace probes of labeled n-vertex tournaments. Every off-diagonal weight is a fourth root of unity. The bank recovers the switching class, distinguishing global reversal, in spite of additive errors of absolute size <n^(1/2−η) in the good readings and any prescribed fraction strictly below one half of wholly wrong readings. This is optimal order even for noiseless adaptive recovery in the discrete global unit-phase family. The exponent 1/2 is not claimed here. The proof uses the established polynomial Littlewood–Offord theorem, not Schanuel, and does not give an efficient adversarial decoder.

## Setup

In the [global unit-phase cubic model](https://github.com/eliottcassidy2000/math/blob/9f47efb415478e03a1714949a67b6d9131bb3c0f/05-knowledge/results/euclid_all_triangle_trace_exact_fourth_moment_and_noise_margin_20261212.md), take independent ε_e in {−1,+1}, z_e in {0,1} on every unordered edge. The upper entries are S_ij ε_ij i^(z_ij), lower entries Hermitian conjugates, diagonal zero. Write F for the difference of the two traces divided by 12. Let E be a discrepancy graph after minimizing its edge count k over switches. We may perform such switches without changing either trace. The support of F consists of odd triples of E. Their number t satisfies 3t≥nk by normalizing in turn at every root. Conditional on all phase bits, each surviving triangle is a distinct cubic monomial in the edge signs with coefficient ±1.

## A uniform rank bound of order n

Use rank in the sense of [Meka–Nguyen–Vu, Theorem 1.6](https://theoryofcomputing.org/articles/v012a011/v012a011.pdf#page=3): the number of variable-disjoint monomials of top degree with coefficient of absolute value at least one. The proof splits sparse and dense discrepancy, not sparse and dense input tournaments.

- If k≥n/4, greedy selection finds at least t/[3(n−2)] pairwise edge-disjoint discrepancy triangles, which is Ω(n) since t≥nk/3. Survival of these triangles under the independent phase bits is independent fair Bernoulli, so except with probability exp(−Ω(n)), Ω(n) selected monomials survive. Conditional on the phases this is cubic rank Ω(n).
- If 1≤k<n/4, first freeze **both** the sign and phase bits on E. An odd triple with three discrepancy edges is now constant. An odd triple with just one discrepancy edge gives a degree-two monomial on the two other edges; those two edges uniquely identify the triangle, so none of these terms combine. The number t₁ of one-discrepancy-edge triples is at least k(n−2)−2 binom(k,2)=k(n−k−1). Indeed in the first edge-incidence count, a triple with two edges contributes two and one with three contributes three; the subtracted adjacent-pair count covers both. Any nondiscrepancy edge xy belongs to at most d_E(x)+d_E(y)≤2k such pairs. Greedy selection therefore finds at least t₁/(4k) variable-disjoint pairs, again Ω(n). Conditional on the frozen bits, the selected terms have independent fair survival because each depends on its own two remaining phases and a fixed third phase. Except with probability exp(−Ω(n)), the surviving polynomial has quadratic rank Ω(n).

The frozen bits in the second case can be arbitrary. The rank event is taken over phase bits before averaging the remaining Rademacher signs. This avoids assuming independence of intersecting triangle terms.

## Bank size and adversarial tolerance

At fixed degree two or three the second bound in Meka–Nguyen–Vu Theorem 1.6 is O((log r)^A/√r) in any interval of length one, with absolute A here. Conditional on the rank event and covering an interval of length O(n^(1/2−η)) by unit intervals, a fixed pair fails to separate by 2n^(1/2−η) in an individual **trace** with probability at most O(n^(−η)(log n)^A)+exp(−Ω(n)), hence ≤n^(−η/2) for all sufficiently large n. Constants absorb the factor 12 between F and the trace.

For any fixed 0<δ<1 and N independent probes, the probability that a fixed pair fails on at least δN slots is at most 2^N n^(−ηδN/2). There are at most 4^m pairs of switching classes for m=binom(n−1,2). Thus N=ceil(C_(η,δ) m/log n) makes the total failure probability less than one for a sufficiently large constant. A common bank separates every pair by at least twice the allowed error on at least (1−δ)N slots. Hence any b arbitrary wrong readings and s flagged erasures with 2b+s<(1−δ)N are correctable. For any prescribed wrong fraction κ<1/2, choose δ<1−2κ; the order of N is unchanged, with its constant depending on κ. The proof is consistency decoding, not an efficiency claim.

Each discrete unit-phase probe is a multiple of six, bounded in absolute value by 6 binom(n,3), so has only O(n³) exact outputs. Distinguishing all 2^m classes requires Ω(n²/log n) noiseless readings even adaptively. This lower bound is specific to the discrete global unit-phase family; it is not a lower bound for arbitrary exact real-valued probes.

## Square-root margin ceiling

For any fixed bank of unit-magnitude Hermitian cubic probes, fix an edge and average over a uniform labeled tournament paired with its one-arc flip. In a given probe the trace difference is 12 times a signed sum over the n−2 triangles through that edge, with deterministic coefficient magnitudes at most one. The distinct triangle sign monomials are orthogonal under the uniform tournament, so the expected squared difference is at most 144(n−2). Consequently the average fraction of slots separated by at least L is at most 144(n−2)/L². A bank promising such separation in at least a fraction β of slots for *every* inequivalent pair must have L≤12 sqrt((n−2)/β). The same argument permits arbitrary unit phases, not just fourth roots. Thus the exponent 1/2 cannot be exceeded at any fixed positive relative distance. Attaining the exact square-root scale and O(n²/log n) probes simultaneously remains open here.

## Archive crossover

The fourth-moment proof detects tetrahedral dependencies among triangles. The near-square-root margin uses a different handle: cut-minimal support makes dense differences have many separate cubic monomials, while sparse differences can be conditioned down to many separate quadratic monomials. This is why neither a single noisy extracted triangle nor a counting argument on differing pairs alone gives the result.
