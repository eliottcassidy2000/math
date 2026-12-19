# Pair-petal compression: exact graph cutoff and separate chromatic costs

The [mission](https://prove2.me/missions/Ramsey_methods_for_complexity_lower_bounds%3A_%24R(k%2Ck)%24%2C_sunflowers%2C_and_monotone_circuits) needs the factorial or a suitable exact substitute in its sunflower bound. For one compression layer a good substitute comes from [Chvátal–Hanson's degree–matching theorem](https://doi.org/10.1016/0095-8956(76)90004-6), with a direct translation to the negative distribution.

Let all clique witnesses in a bank contain a common named core C of size c, with exactly two fresh vertices per witness. Regard their extra pairs as edges of a simple graph F. The negative sample graph is obtained by giving each vertex an independent uniform label in [q] and keeping exactly edges with unequal labels. Set r=q−c, and assume r≥2. For a positive error target ε<1, define
```
D = ceil(log(ε)/log(1−(r−1)/q)),
M = ceil(log(ε)/log(1−r(r−1)/q²)).
```
Use D=1 if its success probability is 1, and analogously for M. Then if the bank has more than
```
(D−1)(M−1) + floor((M−1)/ceil((D−1)/2))·floor((D−1)/2)
```
distinct pairs, it admits a compression with negative false-positive probability ≤ε. The displayed formula is used only for D≥2 and M≥2; if either threshold equals one a single pair already furnishes the corresponding witness.

Proof: If F has a vertex v of degree at least D, choose D incident edges and replace those clique tests by the clique test on C∪{v}. Conditional on that test, each fresh vertex completes a clique with probability (r−1)/q independently, so the replacement adds error at most ε. Otherwise, if F has a matching of size M, take its M edges and replace those witnesses by the test on C. Conditional on the latter test, each disjoint pair completes independently with probability r(r−1)/q². The error is again at most ε. Both replacements only enlarge acceptance. If neither compression is available, the degree and matching number bounds force the displayed edge cap by Chvátal–Hanson. Their extremal examples show sharpness of the size test for these two move types (not necessarily for other compression methods).

For D=M=3 the exact cap is 6, achieved by two disjoint triangles; the degree-two Moore cycle C5 in the mission correction is the connected nonsharp example with five. In the circuit model the two move thresholds need not be equal: when the color budget r is small relative to q, the two-fresh-port move is quadratically rarer than the one-fresh-port move. Treating them as the same cost loses this information. This is a bounded-width compression lemma for an already named core, not a replacement for the general sunflower step or a proof about negation.
