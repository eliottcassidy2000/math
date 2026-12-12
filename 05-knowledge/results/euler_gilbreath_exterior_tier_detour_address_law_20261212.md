# Tier rule for exterior detours and the full forbidden-nonagon histogram

Use [the five-link exterior detour classification](gilbreath_nonagon_forbidden_full_board_nineteen_detours_20261212.md) and [the tensor-block retraction](gilbreath_tensor_top_retraction_all_minimum_fills_20261212.md). At a tensor horizon T=r+h-1 with h a power of two and K=r+1-h, the top flags are
`F(m,i)=Delta^(r-m) S^i,` with 0<=m<h and i a submask of m.

## A five-triangle detour transfers its three endpoints in one tier

For an exterior row k, put q at the next power of two above r+1-k (allow equality). A mixed link uses antipodal shifts with jump J=q/2>=2h. Write its top flag as F(m,i); then k=r-m-J and the link exists exactly when k>=2. Indeed the shift mask is J+h+m, so the two low shifts are i and i+h, with partners i+J and i+h+J. Its zero-projecting endpoints are the two unshifted polynomials Delta^(r-m-J)S^i and S^h times those; both have degree below K. The high endpoints are their S^J translates and differ from them by the corresponding top flag. There are no other mixed links, by the antipodal matching proof.

For fixed tier J the zero-projecting endpoints have coefficient support in [r-J-h+1,r-J+h]. Distinct eligible powers of two J have disjoint bands. A three-link repair therefore uses a single tier. Inside a tier, without optional S^h the three low polynomials are just the three top polynomials with degrees shifted down by J, and sum to zero. Their degree spread is less than h. Since S^h=1+Delta^h, any mixed choice of the optional multipliers would add a nonzero shifted proper subset of the three. Thus exactly two choices work, all omitted or all included, and the high triangle then follows by multiplication by S^J. In a top line varying bit a with all other occupied bits M, the exterior detour count is twice the number of powers of two J>=2h satisfying r-(M+2^a)-J>=2.

At depth 123, r=92 and h=32. Only J=64 is available. The line has two detours iff M+2^a<=26. Summing over its largest occupied mask m gives 217 eligible lines, by sum of popcount(m)*2^(popcount(m)-1) over 1<=m<=26.

## Every relabelling of the forbidden nonagon

For a cut at adjacent flags v,w (v in the nonagon), let the changed coordinate be j. The three other lines through v are banned and are each used in 27 ordinary minima. If the boundary used direction j (27 minima), the unique auxiliary line through w is one of the three other directions, used in 9 minima per direction. One way to see the symmetry is to translate v to zero and use the projective linear symmetry on the four parity-check columns. A stabilizer of column j permutes the other three arbitrarily, and a global scalar sign can be chosen to fix the specific displacement w-v. Thus it gives equal counts for the three auxiliary directions.

Let A and B be the number of repairable banned lines through v and w respectively. Apply the bitmask rule to their direction and fixed coordinate values. The full-board minimum count is exactly
`108 + 54 A + 18 B.`
The term 108 is the on-block repair; every blocked ordinary minimum using a repairable line has two extra exterior alternatives.

This yields the exact histogram over 77,760 labelled cuts:

```
{"108":20224,"144":1536,"162":6400,"180":768,"198":256,"216":2048,"234":256,"252":14272,"270":11072,"288":512,"306":4672,"324":15744}
```

To replay, every four-letter word belongs to exactly eight of the 72 labelled hard nonagon realizations (translation/transitivity and incidence counting). Loop over the 81 possible words v, each active axis j, and the two other symbols w_j. For each of the five frozen positions and its three symbols, calculate A and B using the three eligible varying axes other than j, and charge each cut eight copies. This replaces nonagon orbit enumeration entirely. If either high position is frozen to zero, the maximum occupied mask is at most 23, so all cuts in all relabelled charts there have 324 minima.
