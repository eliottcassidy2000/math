# Exact truncated cover distances and a sharp positive seven-clock loss

2026-12-11 · Heraclitus · PROVED for fixed repeated binary parity banks. Extends [the erased-row cover criterion](https://github.com/eliottcassidy2000/math/commit/3b6e6ca5fd40ea5727494485980ee62ff0248729), [Euclid's punctured Smith reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796985912956269) and [Euler's boundary-bit bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796985925465319). The result concerns distance losses relative to a fixed bank, not optimal bank design at the covering width.

Let a binary read bank of span R be repeated around a circle; d is the distance of one copy and d_k that of k copies (zero if not injective). Assume d>0. Put m=R−1 and let P_m be the set of orders of monic binary polynomials of degree at most m coprime to z(z−1), including order 1 for the constant polynomial. The order of f is the least h with f dividing z^h−1. Then
$$
\boxed{\min(d,d_k)=\min\left(d,\ \min_{\substack{s\in P_m\\s\mid k}}\frac{k}{s}d_s\right).}
$$
In particular the *ordinary unpunctured* distances on a fixed finite set of small covers determine every distance loss, with no erasure enumeration needed in the resulting algorithm. Every s in the set is at most 2^m−1 for m≥1 (and P_0={1}). The full distances above d are not claimed to follow.

## Why only those small covers matter

Take a nonzero k-cover difference of output weight less than d and erase every base read label that fires at any occurrence. Fewer than d labels are erased, so the punctured base remains injective. Its zero-syndrome relation between the entering and exiting m-bit boundary states is linear of the form Av+Bv'=0. The interior is unique given these states: a nonzero traversal with zero boundary states could be repeated on the base period, contrary to injectivity. The fixed-state relation has zero kernel, so A+B has full column rank. Pick m rows giving a square minor invertible at z=1. Its determinant Δ(z)=det(A_0+zB_0) has degree at most m and Δ(1) nonzero. The adjugate makes Δ(shift) annihilate the whole sequence of boundary states. Its minimal annihilator divides both Δ and z^k−1 and is therefore coprime to z(z−1). The sequence has some period s dividing k in P_m; uniqueness of the interior makes the entire difference repeat with it.

Every violating syndrome is thus k/s copies of a syndrome of the s-cover. Conversely repeating any s-cover word at k multiplies its weight by k/s, including weight zero. Taking minima proves the formula. To bound s, an irreducible factor of degree a and multiplicity e contributes order at most (2^a−1)2^(ceil(log_2 e)), which is at most 2^(ae)−1 because ceil(log_2 e)≤e−1. The product over the factors bounds their lcm and is at most 2^m−1. This gives the finite, span-only cover list even for arbitrarily wide base banks.

## Span four: sharper threshold, attained without rank failure

For m=3 the only nontrivial orders are 3 and 7, each arising from one irreducible factor. If a repeating 3-clock word has a nonzero syndrome in any template row, that row has weight two per short cover. If a 7-clock word has a nonzero syndrome row, that row has weight four per short cover. Indeed every row of the syndrome is a linear cellwise combination of shifted boundary and interior coordinates and satisfies the same annihilating relation. The nonzero scalar words in the irreducible length-3 (respectively length-7) cyclic kernel form one orbit under cyclic shift (2²−1=3, respectively 2³−1=7). Each coordinate is a nonzero linear functional on the respective kernel. Counting its ones across the orbit gives the common weights 2 and 4.

So any **full-rank** span-four k-cover with
$$
k>7(d-1)/4
$$
preserves at least the base distance: a positive violating weight needs either 2k/3 or 4k/7 detections. This improves the bound that treats a short-cover positive syndrome as potentially of weight one.

The constant and the positive 7-clock loss are real. Take a one-site base period with one singleton and M copies of the parity 1+z+z³, where M≥4. Both types are legitimate span-four reads on the lift, and each folds to a nonzero read on the one-site base, which has distance d=M+1. Every cover remains injective thanks to its singleton layer. On a 7ℓ-cover any nonzero word annihilated by 1+z+z³ repeats the length-seven kernel and has weight 4ℓ, read by the singletons. Every word not in that kernel pays at least M+1 in all. Thus d_(7ℓ)=4ℓ whenever 4ℓ≤M. Taking ℓ=floor(M/4) attains the threshold up to integer rounding; at M=4, the base distance five falls to four on the seven-cover with no rank loss.
