# One faulty raw read is correctable without rereading it

The [weighted-cut result](https://github.com/eliottcassidy2000/math/blob/76e574453d3f3f18f050aa5757d4fffa9ef89495/research/ramanujan-gilbreath-mixed-reference-pair-error-distance.md) corrects one error in a *paired* bit. That does not directly correct an erroneous shared baseline or singleton raw reading. For a frozen single-negative reference at every dyadic P≥16, we can correct one arbitrary raw mod-16 symbol, with **no board reread and at most 33(P−3)+10 raw configurations**.

Write F(empty), F(g), F(g,h) for raw mod-16 evaluations at the reference, at the one edited gate g, or at two distinct edited gates. Here g,h are mod-four-invisible gates and the evaluations use the same unknown binary source vector as the paired-bit model (fixed exterior). The mixed read F(g,h)−F(g)−F(h)+F(empty) is zero or eight times the earlier parity mask. We now retain these raw symbols instead of assuming that the resulting mixed bits err independently.

## Calibration pairs with identically zero mixed term

Every invisible gate has at least two distinct partners with zero mixed term at every reference. Gates on the same depth are incomparable, so any two of those are a zero pair. If n=P−1−u, the width of the invisible row is n+1−2^wt(n), by Lucas. The only rows with one or two invisible gates have n=2 and n=5 respectively: solving n+1−2^wt(n)∈{1,2} gives these cases. For n=2 the lone gate is (P−3,1), with height-one partners (1,3),(1,7); their Lucas bridge vanishes since displacements 2 and 6 are not submasks of P−4. For n=5 the two gates at height P−6 have indices 2 and 3. Each has partners (1,1),(1,5): the former cannot reach either gate, and the latter has displacement 3 or 2, neither a submask of P−7. This works already at P=16. In addition, choose three disjoint zero pairs at height one: there are P/2−1≥7 invisible gates there.

## A linear-size bank

In the weighted multigraph of active two-source experiments, keep at most 3(P−3) edges while preserving distance at least three. To do so, take a spanning forest, delete its edges, and repeat twice. For any cut with fewer than three edges chosen so far there is still a crossing edge in the remaining graph, so its spanning forest contributes one. Distinct parallel edges represent distinct later witnesses, and are therefore different raw double configurations.

Read each retained double configuration and its singleton endpoints, together with the shared reference. For each of these active singleton endpoints also read the two zero-pair configurations described above and their partners' singleton values. Read the three disjoint height-one zero pairs and their six singleton values. Deduplicate all configurations. With E≤3(P−3) active experiments, the count is at most 1+3E+8E+9; this deliberately allows overlapping calibration pairs.

## Distance proof on raw symbols

Consider two unknown vectors differing modulo the constant vector. Suppose that at most two raw symbols differ.
* If the shared baseline differs, at most one other symbol differs. One of the three disjoint height-one zero-pair identities then has all three nonbaseline symbols unchanged, impossible.
* With equal baselines, if an active singleton differs, at most one other symbol differs. The singleton's two zero-pair identities have distinct partners and distinct double configurations, so one identity has both other symbols unchanged, again impossible.
* Thus all active singletons and the baseline agree. At most two active doubles could differ, which would yield at most two differing paired bits. The retained multigraph has cut distance at least three, a contradiction.

The raw code therefore has distance at least three for the desired message quotient, even if different representatives of the same message have distinct raw words. It corrects one wrong raw mod-16 symbol (or two known erasures). This is still an experiment on a frozen transport, not a claim that editing the same prime tape realizes independent physical boards.
