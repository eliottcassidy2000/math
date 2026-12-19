# Overlapping prime shapes: border, wheel and phase laws

**Status: proved** for overlaps of genuine consecutive-prime windows and for finite CRT/phase feasibility. Positive wheel mass is not a lower bound on actual primes.

Connect the [prescribed-shape dilation and interior composite guards](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/gilbreath-midpoint-positive-gap-lift-and-affine-prime-template.md), the [composite-guard ranking](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/gilbreath-trigram-composite-guard-ranking-through-29-and-100-trillion.md), the [2/4/6/8 sandwich wheel](https://github.com/eliottcassidy2000/math/blob/35f75aaf04890b51c85fe5006577b9fea3b184db/research/weil-zeckendorf-twin-sandwich-six-state-carry-board.md), and the [golden carry chamber bound](https://github.com/eliottcassidy2000/math/blob/da366208ddddd6116f821e0b5a9bc30463d27101/research/weil-fourth-step-golden-chambers-and-gilbreath-sign-source.md). Rather than testing one isolated window, ask how many copies could start a fixed distance apart.

## 1. An adjacency law absent from a marked endpoint-only tape

Let A={a₀=0<a₁<…<a_m=H} be the offsets of an exact consecutive-prime block, and let g=(a₁−a₀,…,a_m−a_(m−1)). If the same block starts at x and x+s with 0<s<H, then s=a_j for some j, and g_i=g_(i+j) for every 1≤i≤m−j. Indeed the second start is a prime in the first window, so it must be listed there. In their common interval the two lists must agree, including the last prime of the first window. Conversely that border equality is sufficient for consistency of their endpoint/interior-composite labels on the overlap, not for existence of those primes. For copies at k starts x,x+s,…,x+(k−1)s with s<H the same border is sufficient for overlap consistency across all pairs: each piece meets the union of earlier pieces on the interval shared with the immediately previous piece. An unbordered gap word therefore has starts spaced by at least H, a packing bound regardless of any sieve.

This uses actual adjacency. Merely observing that all listed offsets are prime (or bounded almost-prime) would not justify it. A finite integer absolute-difference shape plus a dilation determines the offsets only when it specifies the original gap lengths as well.

## 2. Exact finite-prime clump law

For any prime ℓ not dividing s, write B=s⁻¹ A mod ℓ and let d₁,…,d_b be its circular spacings in Z/ℓ (a singleton has spacing ℓ). The exact number of allowed x residues for k translated copies is

    C_ℓ(k) = Σ_i max(d_i−k, 0).

Each occupied B site forbids k positions to its right, including itself, on the normalized circle: the forbidden set, up to reflection of the x coordinate, is B+{0,…,k−1}. A gap of spacing d contributes exactly (d−k)_+ uncovered sites. When ℓ|s the answer is instead ℓ−|A mod ℓ|. Thus a far genuine clump requires **k<max d_i** for every ℓ∤s; “far” means x exceeds the primes used as divisibility guards. Unlike multiplying an independent prime density per copy, this bound can give an exact zero after one extra copy. The joint finite-wheel fraction is ∏_ℓ C_ℓ(k)/ℓ by CRT. Verified 231,166 cases over all nonempty sets and unit steps at 3,5,7,11 for k=1,…,ℓ.

Examples:
* A={0,2,6,8} is the sandwich at centers 2 and 8; start 101 realizes it. Its gap word (2,4,2) permits the overlap s=6, but at ℓ=5 the normalized offsets are {0,1,2,3}, whose longest spacing is 2. So two overlapping copies are impossible above 5, although the gap word and all of its internal comparison bits agree. For the actual start 101 the second copy would demand 115.
* A={0,4,6,10} permits the same overlap. At 5 the normalized set is {0,1,4}, longest spacing 3, hence at most two copies. The actual primes 97,101,103,107,109,113 realize two overlapping copies starting at 97 and 103; a third would demand 115. The ceiling is attained by consecutive primes.

## 3. Put back the carry chambers

Let θ_x={α(x+1)} with α=1/φ. For an open carry chamber I of length δ<1/2, requiring every copy to start in that same chamber leaves exact phase mass

    (δ−(k−1)‖sα‖)_+.

For k≥2 lift I to a real interval. Every consecutive lifted difference has magnitude <1/2 and hence must be the same signed representative of sα. The intersection is the interval left after shrinking by (k−1)‖sα‖, or empty; k=1 is immediate. The argument applies to any such partition, not only the archive's golden strips. With several chambers, sum this expression over chambers if all copies must use the same one. This identifies which gaps disappear from a limiting gap distribution: each chamber contributes its width minus a fixed trimming length, if positive. It is not just a test against the minimum width. On each fixed allowed wheel residue the initial phase is uniform by irrational rotation. Thus for the purely local/phase experiment the wheel product and phase factor multiply exactly as a natural density. Interior composites and consecutive-prime occurrence are not asserted by the positive product.

**What this buys for Gilbreath:** repeating one exact tape has three distinct obstructions: its overlap border, circular coverage of the joint endpoint set, and erosion of the common phase. They give rigorously non-random dependencies between overlapping prime starts even where individual chambers admit the shape. They do not yet control a run whose absolute gap magnitudes keep changing while its comparison bits stay the same.
