# A sharp Gaussian law for the Hamilton-height gap of a metagraph line

With the usual tiling sampling (fix a directed spanning spine, choose independent fair chords, pair with the tiling that reverses all chords), put Y=H/(n!/2^(n−1)). Then

    n^(3/2) (Y−Y') → Normal(0,32) in distribution,
    n^(3/2) E|Y−Y'| → 8/√π.

This is along tiling lines with multiplicity, not uniform unweighted metagraph class pairs. It sharpens [the O(n^(-3/2)) result](hadamard_metagraph_line_gap_three_halves_20261212.md): at that scale the fluctuation comes entirely from the two named spine endpoints.

From the exact Walsh expansion, write the gap as the quadratic contribution −4(c_1−c_n)/(n)_2 plus higher terms, where c_i is the independent-chord part of the score. We show that the higher terms cost O(n^(-2)) in tiling L¹.

1. Degrees ≥8 have ordinary L² norm O(n^(-2)) by the earlier exact support count (k−c≥4), as do the degree-six supports with at most two components. These full sums are relabel-invariant, so weighted Cauchy–Schwarz transports their L² bounds to tiling L¹ for both endpoints.
2. A connected support with four distinct edges has at most five vertices. Its odd-under-chord-reversal part has at least one forced spine edge. There are O(n^4) possibilities before substituting the forced signs. For any remaining nonempty chord set, there are only O(1) ways to restore the missing spine edges: each forced segment is attached to some chord endpoint, runs along the fixed spine, and has length at most four. So after substitution, Walsh orthogonality on the chord cube gives L² norm O(n²). This applies to the single length-four path and to the quartic part of the wedge-overlap correction.
3. In the wedge-overlap correction's degree-two part (the shared edge squared out), a pair of leftover edges has coefficient O(n) if they meet, O(1) if they are disjoint. A surviving odd term has one spine and one chord edge. For each chord there are at most four meeting spine edges and O(n) disjoint ones. Hence each remaining linear coefficient is O(n); O(n²) different chords give L² norm O(n²). Combining this with step 2 bounds the normalized odd overlap part by O(n^(-2)). The W² part of the degree-four wedge product already differs by O(n^(-2)) in L¹, as proved in the previous note (W is the signed total of all wedges).
4. For degree six with three disjoint wedges, classify them as a with no spine edges, s with one spine edge, and z with both edges on the spine. An odd surviving term has odd s≥1, with a+s+z=3. After deleting the fixed signs, there are O(n^(3a+2s)) chord supports (a wedges and s single edges). For a particular support there are O(1) ways to recover the spine edge on each mixed wedge, and O(n^z) ways to place the all-spine wedges. This gives tiling L² norm O(n^(z+3a/2+s))=O(n^4) before normalizing by the degree-six denominator. There are finitely many cases. This also costs O(n^(-2)) after normalization.

Thus the remainder, multiplied by n^(3/2), tends to zero in L¹. The endpoint difference c_1−c_n consists of 2(n−3) independent fair signs plus twice the independent chord 1–n. Its variance is 2n−2; the elementary independent-sum CLT gives (c_1−c_n)/√(2n) → Normal(0,1). The normalized endpoint variable also has bounded second moment, so its absolute first moments converge. The displayed constants follow.

The former O(n^(-1)) estimate only compared scales. This identifies which relations actually carry the leading fluctuation: the interior Walsh contributions cancel or are smaller after the forced path is retained. It still does not give a local limit theorem, hence does not certify individual integer heights.
