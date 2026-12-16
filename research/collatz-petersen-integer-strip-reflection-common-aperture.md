# Signed strip banks mirror exactly at integer cells, but the raw baseline does not

2026-12-16. This answers the rail comparison for [missing-color Petersen triple matchings](https://github.com/eliottcassidy2000/math/blob/4b0b1a3bf0a3c1e8052bd5869c021cc1bfc0b016/research/petersen-three-triple-checks-full-matching-census.md), using the [real strip reflection](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) and [integer product lift](https://github.com/eliottcassidy2000/math/blob/0d051b388c1fe12d23d4bf87ffeccb24913f17c8/research/collatz-literal-strip-bank-crt-product-lift.md). For a finite template admitting integer strip witnesses with strict wrap slack, both rails can realize the **same entire support bank** in an arbitrarily large common square of radius O(M^(1-1/k)) for k>=2 named products and comparable minimum orders M. This is not a claim about a predetermined crop radius, nor a construction of a missing-color match at low wrap count. An exact raw-parity identity below explains why the support transfer need not preserve class decoding.

## Reflect the integer strips, including their endpoints

Write the plus smaller orders as m_i^+=phi_i M^+ + delta_i, with g=12 and the larger rival m_i^++g. After fixing an admissible common progression take M^+=M0+Lz, M^-=-M0-g+Lw, with L large enough that every phi_i L is divisible by 1536 and every product slope theta_e L is integral. Then T=M^++M^-+g=L(z+w), and put
```
m_i^- = phi_i T - m_i^+ - g.
```
The reflected orders are positive for large w; the expression depends only on w. Their required root progression and residues follow from m_i^-=-m_i^+-g mod 1536, so each sufficiently large order comes from the appropriate actual merger family.

For a chosen plus product in an eventual slope atom, P^+=theta M^++eta, reflect by
```
P^- = theta T - 1 - P^+ .
```
The minus one matters: if theta=j phi_i, then the condition j m_i^+ <= P^+ < j(m_i^++g) is equivalent on integers to j m_i^- <= P^- < j(m_i^-+g). If slopes differ, neither product is in that strip for sufficiently large roots. Thus all exact flip supports carry over, including triples, and strip endpoint equality causes no one-point exception. Strict slack theta<W+1 ensures both products meet the same asymptotic wrap cap.

## Use the same trial factor on both rails

For each e write P_e^+=A_e z+B_e and P_e^-=A_e w-B_e-1. Choose the same pairwise coprime factors t_e of comparable size S in both rails, each coprime to A_e, as in the integer-lift construction. Solve the two separate CRTs t_e|P_e^+ in z and t_e|P_e^- in w, using the same modulus N=product t_e. Take each representative in [N,2N). Both roots are then comparable to N, and each rail realizes its product at (t_e,P_e/t_e). All cells fit the same square with radius O(N/S)=O(M^(1-1/k)) for k>=2. Paying twice as many independent factors would give a weaker exponent; it is unnecessary because the reflected roots can have distinct representatives. This says that at the level of feasibility on infinite reflected progressions, no missing-color support bank is inherently confined to one sign. Different finite fixed crops can still have different factorizations.

## Track the raw bits separately

Normalize each raw residue parity by XOR with the parity of its known product; since every order is odd, that reads the quotient parity. Pair each plus order with the **opposite** member of the minus merger pair. At a row of slope theta the corresponding raw normalized bits differ by the scale mask
```
K_theta(i) = [theta/phi_i is a positive integer].
```
If theta/phi_i is not integral, both quotients have its floor for sufficiently large roots. If theta=j phi_i, put x=P^+ - j m_i for the chosen plus order. For the opposite minus order the offset is -1-x. One quotient is j, the other j-1, even if x=0 or -1. This establishes the mask independently of which order in the pair was used.

Taking the XOR of the two possible bits at a given scale cancels K_theta(i), recovering the equal strip supports. But K_theta need not be independent of i, so it is not generally a globally subtractable row calibration for a hidden vertex. If theta misses every integral wrap, or aligns at every scale, it is a constant mask: then raw class distances and adaptive strategies do transfer after a known bit complement. This is why an off-strip class vote away from any threshold is more portable than an arbitrary raw class bank, even though both are literal cells.
