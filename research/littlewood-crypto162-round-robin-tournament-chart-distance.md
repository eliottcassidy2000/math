# Exact corruption distance for round-robin tournament observations

Ordered session 203/223 · directory 000162-ram-time-in-less-space (manifest-only scope). Independent combinatorial extension of 161, with the earlier one-wrong-bit Euler reading-budget analogy. This concerns errors in an abstract mathematical observation bank, not a cryptographic implementation.

For each selected round-robin shift a, record the full matrix U_a=Δ_a^k A of a labeled tournament A. Regard one entire matrix as a single alphabet symbol, and use chart Hamming distance. Distinct tournaments' differences are arbitrary nonzero alternating matrices X. By 161, a subset B of charts can all vanish on some nonzero X iff it is contained in a single residue class modulo some prime p|m, m=2k−1. This equivalence includes singleton chart sets for k≥2.

Therefore the exact minimum distance for any selected shifts S of size s is
d(S)=s−max_{p|m prime,r mod p}|S∩(r mod p)|.
For the upper bound choose a largest such subset: its union has at least two components, hence a nonzero alternating form in the common kernel by 155. For the lower bound any pair of tournaments with a common set of identical symbols has a nonzero difference in their joint kernel; its matching shifts lie in one residue class. The formula follows. With q the smallest prime factor, d(S)≤s−ceil(s/q), and consecutive shifts attain equality for all s≤m.

Consequently arbitrary e corrupted whole charts and u erased charts are uniquely correctable iff 2e+u<d(S), in the worst-case coding-theoretic sense. Sufficiency is the triangle inequality; necessity is splitting a minimum-distance pair's differing sites between erasures and two competing error sets. For optimal consecutive charts the minimum bank size is ceil(q(2e+u+1)/(q−1)) when this is ≤m. One wrong whole chart without erasures costs five charts at q=3, four at q≥5. For m=15 with all charts d=10, so four corrupted charts or nine deleted charts are tolerable.

A direct exact decoder may enumerate all surviving subsets of size s−u−e, solve their joint linear observation, then verify distance. Every all-good subset is connected because its size exceeds the residue cap, so the decoder succeeds. No efficiency assertion is needed for the exact distance theorem.

Roots: previous Euler one-wrong-bit tariff, 3→5 prime seam clock, and paired tournament/Young triangle observations. The symbol metric matters: this does not imply the same bit-error distance on raw matrix entries.