# Thirty-eight anchored septenary coordinates are impossible, even with repetitions

The anchored seven-symbol rainbow width is at least **39**. This excludes width 38 without needing to fit the [70 local equality graphs](https://github.com/eliottcassidy2000/math/blob/5d13ecf531765c115879ad0dbf305e04f5a283dd/research/septenary-anchored-rainbow-extremal-pair-graphs.md) together. The [49-coordinate construction](https://github.com/eliottcassidy2000/math/blob/36a7319aaf0a4e500c4073c4984a414bc9d6e424/research/weil-septenary-anchored-rainbow-38-to-49.md) gives the other end. The lower bound allows unbalanced coordinates.

Normalize each coordinate by its seven distinct anchor symbols, and consider the six positions outside the anchor. For each target pair {u,v}, let W_uv count all source-pair occurrences of those two different values. The [integer weighted-K6 bound](https://github.com/eliottcassidy2000/math/blob/3f1d59abbcf2bfdd9f20d77c0cd3add835789b9a/research/riemann-septenary-rainbow-anchored-lower-bound-unbalanced.md) gives W_uv≥27: each of the 20 source triangles needs at least five edges with multiplicity for every named target pair, and these triangle constraints force total weight at least 27.

Suppose there are 38 coordinates. Put S_uv=W_uv−27≥0 and let d be the total number of same-symbol source pairs (summed over all rows). There are 15 pair positions per coordinate, so exactly
```
Σ_(u<v) S_uv = 38·15 − 21·27 − d = 3−d.
```
In particular d≤3. A symbol repeated anywhere spends at least one of these d duplicates, so at most three of the seven target symbols can repeat. Choose any target symbol u that never repeats on the six outside positions. Wherever it occurs, it contributes exactly five mixed-symbol pairs incident with u. Thus its total (W_u=Σ_{v≠u}W_{uv}) is a multiple of five, and its nonnegative incident surplus satisfies
```
S_u=Σ_(v≠u) S_uv = W_u − 6·27 ≡ 3 mod 5.
```
So S_u≥3. If d≥1 this contradicts the entire surplus budget of at most two, using just one nonrepeated symbol. If d=0 then every symbol is nonrepeated, so Σ_u S_u≥21. But Σ_u S_u=2Σ_(u<v)S_uv=6. Both cases are impossible.

The obstruction is gluing: the total capacity and each named pair graph pass separately, but the **incident** surpluses must share the same symbol multiplicities. The modulus 5 comes from the other five physical positions, not from a choice of residue chart. This is a rainbow menu theorem, not a prime-phase realization, and it does not narrow the unrestricted (no common anchor) width.
