# Exact entropy of rising Collatz prefixes avoiding the 19-bit detector

With all prefix affine slopes strictly greater than one, avoidance of Hardy's 19-bit smaller-rival detector has exact exponential rate **0.949946372836… bits per shortcut step**. The count of starts in [1,2^m] with this certificate is 2^(m E+o(m)). The requirement is *affine slope above one at each prefix*, sufficient for a positive no-drop segment; it is not an upper bound on every genuine no-drop segment. This also does not assert any single positive orbit has arbitrarily long such prefixes.

## Weighted avoidance

Let w=1111111111010000011, and weight a word by t per odd bit. Put θ=log(2)/log(3). Let λ(t) be the Perron root of the 19-state prefix automaton for avoiding w, with weights t on ones and 1 on zeros. Then
```
E = inf_{t≥1} (log λ(t) − θ log t)/log 2.
C(z,t)=1+z^17 t^11+z^18 t^12
D(z,t)=(1−(1+t)z) C(z,t)+z^19 t^13
λ(t)=1/(smallest positive zero of D(z,t)).
```
This weights [Hardy's exact unweighted overlap law](https://github.com/eliottcassidy2000/math/blob/e8cc79fd32139fbcbb073231a1fc51d951148ee7/research/hardy-principia-smaller-rival-cylinder-exact-hitting-law.md). The appended detector has weight z^19 t^13. A first hit can overlap it in the whole word or in its proper borders, of lengths 1 and 2, leaving respectively no symbols, 18 symbols with 12 ones, or 17 symbols with 11 ones. Thus its overlap factor is C. Appending one bit weights by z(1+t); eliminating the first-hit generating function gives C/D. Alternatively the automaton directly gives the same Perron root and need not assume anything about other zeros of D.

The state graph is primitive: the empty state has a zero self-loop, a run of 19 zeros resets any state without causing a hit, and each proper prefix is reachable from the empty state. Hence Z_m(t), the total weight of accepted length-m words, grows as λ(t)^m times a strictly positive continuous prefactor locally in t>0. The tilted fraction of ones concentrates at μ(t)=d log λ(t)/d log t. One proof uses the ratio Z_m(te^s)/Z_m(t) and the exponential Markov bound with small positive and negative s. Analyticity and convexity in log t follow from the simple positive eigenvalue and the log-sum-exp formula. The derivative tends to 1 as t tends to infinity, because t≤λ(t)≤1+t (the all-one word is accepted). At t=1 the derivative is approximately 0.499993324, strictly below θ; the inequality also follows with elementary bounds by substituting 0.5000009<z<0.5000011 into the implicit derivative t D_t/(z D_z). Consequently a finite minimizer t_* has μ(t_*)=θ, and t values just above it can realize μ>θ. The latter follows from analyticity and the nonconstant derivative. Bisection in (t,z) gives t_*≈1.70955845058, z_*≈0.369066164713 and the displayed exponent. For comparison, without the forbidden detector the entropy at slope threshold is H₂(θ)=0.949955527188….

## The prefix barrier costs no additional exponential rate

Upper bound: all positive-prefix words have more than θm ones, so their number is bounded by Z_m(t)t^(−θm) for every t≥1.

Lower bound: fix t>t_* sufficiently near it with μ(t)>θ. With tilted probability tending to one, the density is within ε of μ(t), for ε small enough that the whole interval lies above θ. The cardinality of the words in this interval grows at exponential rate at least log λ(t)−(μ(t)+ε) log t. Append 19 zeros. The resulting word considered cyclically avoids w: any crossing occurrence would have to start and end with one and cross the entire zero separator, too long for a detector of length 19. The total slope is still above one for sufficiently large m. Rotate immediately after the unique minimum among the partial log-slopes at positions 0,…,m−1 in the padded word. All subsequent prefixes have strictly positive log-slope, including those that wrap, since the total is positive. Ties between distinct prefix values are impossible by 3^u≠2^v for a nonempty segment of v steps. At most m originals can give the same rotated word, and fixed padding preserves the rate. Let ε→0 and t↓t_* for the matching lower bound. Unlike a fixed zero-run restriction, this retains essentially the full entropy allowed by the precise detector.

The shortcut parity map bijects m-bit words with classes modulo 2^m, as in Hardy's note. Taking the representative in [1,2^m] and applying the affine updates yields the claimed positive starts. [Principia's frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) was a read-only input: the remaining gap is forcing an inverse-fiber witness for a particular positive orbit, not counting finite residue classes.

## Archive crosswalk

- The [Zeckendorf–Ferrers three-sheet chart](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/research/eight-plane-zeckendorf-ferrers-three-sheet-addresses.md) retains carry addresses rather than using only a binary count. Here the forbidden-word automaton replaces the stronger no-adjacent-zero Zeckendorf restriction and retains the correct carry suffix.
- The [marked first-drop tail](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/research/collatz-reciprocity-ray-sharp-first-drop-tail.md) separates prefix slopes from intercepts. Here slopes give a certified subfamily, not the whole no-drop census.
- The [close rival charts with all-prefix slopes](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/three_way_rotation_mixed_trace_collatz_receipts_chanpak_intervals_20261209.md) retain the order of the checks; rotation repositions the mark rather than assuming terminal positive drift implies a positive initial segment. Nemenyi's five-block construction supplies an earlier lower bound, not an upper bound for this language.
