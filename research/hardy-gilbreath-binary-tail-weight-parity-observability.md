# A full aftershock trace recovers the hidden binary tail from parity alone

[Ramanujan's delayed nonclosure](https://github.com/eliottcassidy2000/math/blob/13e8a456773c5bcc28d991a14b412f5d9ca23597/research/ramanujan-gilbreath-aftershock-two-read-delayed-nonclosure.md) gives arbitrarily long matching count prefixes on increasingly wide reachable tails. For a *fixed* marked width L, the count actually becomes a complete observable: L consecutive parity reports recover the tail, or L−1 if its first bit is known. This bound is sharp for binary reports. No part of this asks the true prime gaps to repeat.

## Decoding consecutive reports

Use the same synthetic neutral half-gap-2 appends and remove the known leading zeros at each step. On the L fixed positions let S shift right with a leading zero, D=I+S, and P=D⁻¹ over F₂. One neutral append acts by P. Let ℓ add all entries, so the observed weight parity is y_t=ℓ P^t b. The x=0 emitted count instead starts one step later; the same decoder works, followed by one inverse step.

Apply the forward difference Δ modulo 2. Since P+I=SP,

    (Δ^j y)_0 = ℓ (SP)^j b = (P^(j+1)b)_[L−1−j].

Read j from L−1 down to 0. The right side has coefficient one on b_[L−1−j] and involves otherwise only earlier positions, because P is lower unitriangular. Thus solve b₀,b₁,... one at a time. If b₀ is already known, start with j=L−2 and use just L−1 reports. The same argument on the suffix applies when the first one is marked and preceded by known zeros. The number of binary reports is necessary even adaptively by counting possible tails, all reachable by the inversion given in the cited construction. This is not a lower bound for full integer count reports.

## Exact erasure limit over one full dyadic period

For L≥2 put T=2^s, s=ceil(log₂L). Since D^T=I on width L, reorder the full period's reports as

    z_t=y_{1−t mod T}=(D^t b)_[L−1]
       = Σ_(j<L, j subset of t) b_[L−1−j].

Lucas's theorem identifies z with evaluation of a Boolean polynomial on the s bits of t, where digit subset means inclusion of the one-bits. If b₀ is known, two tails differ only in coefficients indexed j≤L−2. Every such Boolean monomial has degree at most s−1; the index 2^(s−1)−1 occurs and attains degree s−1. Any nonzero polynomial of degree d on s bits has weight at least 2^(s−d): split a variable on which the degree-d term depends and induct using that the weight of the two restrictions is at least the weight of their difference. A degree-(s−1) monomial has weight exactly two. Hence the full-period parity code has exact distance **two** when the first bit is known: it corrects one erased report but cannot correct one wrong report. With the first bit unknown the distance is two for L<T, and one if L=T (the top monomial becomes available).

This operates on a fixed marked binary tail under prescribed neutral appends. It neither closes the short-count dynamics nor supplies a prime-specific cap or a forward bound on moving the seam. It is the same distinction between a *finite horizon read* and a *complete coded trace* that appears in the [inverse Pascal reserve](https://github.com/eliottcassidy2000/math/blob/ad7d94d2e5656c2bc4ecfb831ce00c05db9f3d43/research/weil-gilbreath-exact-pascal-inverse-prefix-reserve.md).
