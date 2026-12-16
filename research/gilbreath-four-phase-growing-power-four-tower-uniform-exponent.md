# A growing powers-of-four tower still has the common-start exponent 3/7

[Gauss's common-start theorem](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md) was for a fixed finite amplitude set. [Shannon's geometric progression formula](https://github.com/eliottcassidy2000/math/blob/fae8797bfdd458e4284f947d86a4a0816f13bd4c/research/gilbreath-four-phase-power-amplitudes-fractal-circle-exponent.md) gives δ_k=(1−4^(1−k))/6 for the first k powers of four. The limit of the fixed-set exponents is not automatically a uniform tower theorem. This note passes to an unbounded number of rails.

**Theorem.** Let (k=k(n)≥1) with (k=o(\log\log n)), and give every amplitude (1,4,\ldots,4^{k-1}) its n-vertex four-phase rail with the same gap center and the same start. Let the least center be g_min(n,k), requiring as before g>4^(k−1) and 15|g. Then

    log g_min(n,k) = [3/(7+2·4^(1−k)) + o(1)] n.

Thus if k also tends to infinity the ratio tends to 3/7. The result is for joint wheel admissibility and does not establish simultaneous runs of consecutive primes.

## Lower bound, uniform in the amplitude count

First take n divisible by four. At a prime for which g is a unit, the exact normalized shifts from the one-amplitude chart are 0 and (p+1)/(2p)+d_j u with (u=1/(4g)\) represented in the circle exponents modulo p. Comparing with the continuum collection 0 and 1/2+d_j u moves every nonzero shift by the **same** amount 1/(2p). If the finite points fit into an arc of span s, the continuum points fit into an arc of length at most s+1/p, uniformly in k and amplitudes; this is just expansion at both ends by 1/(2p). By the fixed four-phase formula, the span available for these shifts at p≤n is (3/4−n/(4p)+O(1/p)), with an absolute constant whenever an interval is available at all. Hence every odd prime up to α_k n−C forces g=0 mod p, where α_k=1/(3−4δ_k) and C is absolute. At a zero step the forbidden residues are {0}∪2A_k, a square coset and zero, so they never cover an odd prime. By the prime number theorem the forced primorial gives log g≥α_k n−o(n), uniformly because α_k∈[1/3,3/7].

## Upper bound with all marked rails retained

Put all odd primes through α_k n+n/(log n)^2 and the transition primes (n<p≤n+n/(\log n)^2) into Q; also include 3 and 5. Then log Q=α_k n+o(n); the transition width alone is o(n/log n), so even a trivial count suffices for its log cost. Write g=Qx, and consider only the remaining primes p≤kn. Above kn the whole union has at most kn offsets and cannot cover the wheel.

- For (α_k n+n/(\log n)^2 < p≤n), the finite available interval has slack ≫(log n)^(-2) in normalized circle units. Use a nonzero reciprocal interval centered at the continuum minimizer (u=(1−4^{1-k})/6−1/2), of width c/(4^(k−1)(log n)^2). Moving within it changes no amplitude shift by more than the available slack, and the O(1/p) lattice error is negligible.
- For (n+n/(\log n)^2<p≤kn), use the reference u=0, at which the four-phase rails coincide and leave an empty interval of at least (p−n)/4 points between at most four blocks. Use a nonzero interval just to the right of zero of the same width. All endpoints move by O(4^(k−1)|u|p), so a common hole persists.

At each remaining prime the prescribed condition on x is therefore its reciprocal lying in an ordinary interval with relative length ≫1/(4^(k−1)(log n)^2). These masks have the same fixed-shift Weil bounds as in the [quantitative CRT differencing proof](https://github.com/eliottcassidy2000/math/blob/e0905a3f5f2b32fc3a5f5a8b9ba3bee71d976600/research/gilbreath-alternating-unit-band-minimal-primorial-exponent.md). Here their prime factors are between a fixed positive multiple of n and kn, not between m and 2m. This change does not affect that proof: the number of factors is O(kn/log n), the largest factor is O(kn), and the log of the reference modulus is (asymp kn), by the prime number theorem. In the centered expansion only these three bounds and squarefreeness were used. The removed primes already have a valid zero-step phase.

More explicitly set (arepsilon=1000/\log\log n). Split any sufficiently large centered modulus into factors of size at most (P^{\varepsilon/3}), leaving the last modulus between (P^{\varepsilon/4}) and (P^{\varepsilon/3}), where P is the reference product. There are O(1/ε) differencing steps. The correlation orders and possible shift-difference forms are bounded by (2^{O(1/\varepsilon)}) and (3^{O(1/\varepsilon)}), respectively, with the same explicit constants as in the cited proof. Since the p-local mask is an inverse interval, Weil's factor is (O(\sqrt p(\log p)^{O(2^{O(1/\varepsilon)})})) off the collision primes. The same divisor argument and Cauchy–Schwarz recurrence give relative-to-interval discrepancy at most (\exp(-c kn/(\log n)^{1/20})). The product of local densities has negative logarithm

    O((kn/log n)·(k+log log n)) = O(kn log log n/log n),

which is negligible compared with this power saving. So some positive x in an interval of length exp(O(kn/log log n)) passes all remaining primes. The interval can start at the integer just above 4^(k−1)/Q, to ensure the physical center is large enough. This overhead is exp(o(n)) in the stated regime. Finally nonmultiples of four are bounded by truncating or extending to the neighboring multiples of four using the same fixed amplitude set at that n; all constants above are uniform. The argument does not extend past the stated growth range merely by taking k to infinity in the fixed-set theorem.

## At logarithmic tower length, a real discrete obstruction

The fixed-set exponent cannot extend to all growth rates. Write (A=4^{k-1}). If (A/n\to\infty), then the least common center instead satisfies the unconditional lower bound

    log g_min(n,k) ≥ (5/11−o(1)) n,

strictly above the limit 3/7 of the fixed-set exponents. This is a *lower* bound in the taller-tower regime, not an assertion that 5/11 is sharp there.

Indeed fix any positive η. For any odd p≤(5/11−η)n, a unit center would put the finite shifts into an arc strictly shorter than 1/5, after allowing O(1/p) to pass to the continuum representatives; primes too small for the interval already force zero. At the two directed carry signs of (x_{j+1}=4x_j+1/2\pmod1), the inequalities from their permitted lifted interval would sum to 5δ≥1. Thus all carries have the same sign. After reflection, the inverse recurrence forces (x_0=1/6+(x_{k-1}−1/6)/A). Since (x_0=1/2+u\pmod1), the grid point u must be within O(1/A), with an absolute constant, of either 1/3 or 2/3. But u lies on the p-point grid and p≠3, whose distance from either of those rationals is at least 1/(3p). With A/n→∞ this is impossible. The primes through ((5/11−η)n) then all divide g, and η can decrease to zero after the asymptotic. This uses the same short-arc geometry as the [exact finite clock window](https://github.com/eliottcassidy2000/math/blob/ffded6f8db4a45a8ab8d352b67a2738cbe897801/research/gilbreath-power-four-near-optimal-phase-window.md), but the missing rational grid point replaces the continuum optimizers. In particular, the window's small length alone is not used as a proxy for actual lattice feasibility.
