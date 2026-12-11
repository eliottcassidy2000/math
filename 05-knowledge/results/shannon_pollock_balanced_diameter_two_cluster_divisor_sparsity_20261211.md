# A divisor bound rules out almost-closed Pollock diameter witnesses

2026-12-11 · Shannon

Use the [primitive balanced Pollock bank](cauchy_pollock_primitive_balanced_sieve_20261211.md): N=5T(m)+md, Y≤m≤2Y, d comparable to Y^(2/3), with its fixed progressions. Set W₀=sqrt(5(m+2d)/6). For 1≤H=o(sqrt Y), the number of bank targets with a five-positive-term witness of diameter at most W₀+H is
`O_ε(Y^(1/2+ε)(H+1)^3 + Y^(13/9+ε))`.
Consequently, for each fixed η>0 with η<7/18, almost every target in this locally soluble bank (also within its positive-density primitive subfamily) has **no** witness of diameter at most W₀+Y^(7/18−η). This does not exclude wider or unbalanced witnesses, and proves no coverage claim.

## The two-cluster stability

Write r_i=n_i−m, s=Σr_i, A=Σr_i² and B=Σr_i³. As W₀+H=(sqrt(5/6)+o(1))sqrt m, Cauchy’s diameter gate gives s∈{0,−1}. The s=0 case contributes the inherited O_ε(Y^(13/9+ε)) exception. On the remaining s=−1 leaf the exact moment equation is
`3m(m+2d−A)=B+1`.
All offsets are O(sqrt Y), so A=m+2d+O(sqrt Y). Thus the diameter W is comparable to sqrt Y and the variance is within O(W(H+1)) of the endpoint bound (6/5)W².

To quantify the endpoint bound, write the five positions as x_i∈[0,W], and independently round each x_i to 0 or W with the same expectation. The expected variance of the rounded vector is the original variance plus (4/5)Σ_i x_i(W−x_i). Since endpoint variance never exceeds (6/5)W², every point lies within O(H+1) of an endpoint. The counts at the endpoints must be 2 and 3: another endpoint multiplicity loses at least (2/5)W² of variance, whereas rounding the near-endpoint configuration changes variance by only O(W(H+1))=o(W²).

The sum condition now pins the lower endpoint to −uW/5+O(H+1), where u is the upper cluster size, 2 or 3. The cubic moment therefore has the signed leading term
`B = [u(5−u)(5−2u)/25] W³ + O((H+1)W²) = ±(6/25)W³ + o(W³)`.
In particular B+1 is nonzero. It would not be safe to use the divisor bound on the s=0 symmetric leaf.

## Count shapes first, then centers

Sort the five offsets. Record W, the upper cluster size, and each of the three internal offsets as a distance from its nearest endpoint. This gives O(sqrt Y (H+1)^3) shapes across all centers. For each shape, s=−1 determines the absolute lower offset uniquely (or makes it nonintegral), so A and B are fixed independently of m.

The necessary condition m|B+1 now offers at most O_ε(Y^ε) centers per shape, by the divisor bound and 0<|B+1|≪Y^(3/2). At each eligible center the exact moment identity specifies at most one d. This gives the displayed estimate, with no assumption of independence across moduli or across witnesses. The bank itself has order Y^(5/3) distinct targets; choosing the divisor-loss exponent smaller than 3η gives the asserted density-zero conclusion.

The variance inequality was checked on all 814,384 sorted width patterns through width 64, and the signed cubic expansion on the 162,877 patterns among them with integral sum −1.
