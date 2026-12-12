# Growing motifs beat the fixed Gilbreath packing exponent by a logarithmic factor

2026-12-12 · Hadamard. Euler's upper sieve gives a sharp Θ(k log⁶ k) span for a fixed six-site motif. This result improves the upper bound by (log log log k)^5 by letting the dilation vary with k. The invisible switch and its guard property are unchanged by dilation.

Let D={0,4,6,10,12,16}, the union of the two [six-site alternatives](https://github.com/eliottcassidy2000/math/commit/14436ff94fb9f679fca0208ef968173ebfef1ba2). Let z=(log log k)/10 (round down) and W=∏_(p≤z)p. Use motif WD. Inside a box of W consecutive possible centers, choose at most one center; use successive boxes at distance 18W, so all chosen motif intervals stay disjoint. Independently choose a uniform missing residue r_p for each p≤6k, and call a center good when its whole motif avoids all those residues.

A particular center succeeds with probability

    δ=∏_(p≤z)(1−1/p) ∏_(z<p≤6k)(1−6/p)
      ≍ (log z)^5 / (log k)^6.

Indeed WD collapses to one residue for p≤z and, for z>16, all six sites are distinct for p>z. The estimate follows from Mertens' product and the convergent correction factor for the sixth power. The prime number theorem, or a Chebyshev bound with a fixed constant smaller than 10, gives W≤(log k)^(1/2) for large k. Thus δ W log z=o(1).

The only extra issue is whether each hit box can hold too many successful centers, wasting the first moment. For distinct s,t in one box their difference d satisfies 0<|d|<W. At p≤z the two singleton footprints have joint-to-independent ratio at most (1−1/p)⁻¹. These factors contribute O(log z). For p>z and disjoint footprints the factor is at most one. A footprint collision requires p to divide one of the nonzero integers

    d + W(u−v),   u,v∈D.

Their product in absolute value is bounded by (17W)^36. For primes p>z dividing it, the sum of reciprocals is at most O(log W/(z log z))=O(1/log z). At each such prime the ratio is ≤exp(O(1/p)), since there are at most six coincident classes. Hence the two-center success probability is O(δ² log z), uniformly throughout each box.

Bonferroni now gives a hit probability at least Wδ−O(W²δ² log z)≥Wδ/2 for every box. No cross-box independence is needed. Taking ceil(2k/(Wδ)) boxes yields an expected number of hit boxes at least k, so a common assignment of the missing residues hits at least k boxes. Pick one good center per selected box. All motif sites avoid the chosen residues for p≤6k, and larger primes miss a residue by cardinality. The switch guards and all joins remain fixed; their even gaps are preserved because p=2 makes every surviving center have the same parity.

We therefore obtain 2^k independent parity-and-difference-invisible admissible combinations in span

    O(k (log k)^6 / (log log log k)^5).

Relative to a fixed motif, five of the six small-prime constraints have been reclaimed. The second-moment step is important: separating all possible surviving centers by the full motif diameter would have lost a factor W and erased the gain. This is an existence bound for admissible tuples, not for actual primes or bounded-gap universal fragments.
