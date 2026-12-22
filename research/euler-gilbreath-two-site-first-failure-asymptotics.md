# First correction to the singleton count below saturation

This extends [Kaczynski's exact prefix compiler](https://github.com/eliottcassidy2000/math/blob/870216c7f3cfd903c41ef5138b609d48a86b9132/research/gilbreath-transitional-ground-sharp-prefix-radii-and-count-compiler.md) and [the one-below count](https://github.com/eliottcassidy2000/math/blob/26fe8b4b33e8a0e9d773b164fffc43b6fe2f41c0/research/euler-gilbreath-one-below-saturation-ground-count.md). Latent observer only.

Fix odd u=T−1≥3 and deficit δ≥1 in the isolating-cut regime (T=4 or δ≤2T−6). Let M=K−T grow, d=K−δ≥2u, b=d−2u. In the uniform candidate bank each of u rows independently omits a uniform δ-subset of M sites, and ground buys a uniform b-subset from 2M physical contacts, independent of those rows. Total population is binom(M,δ)^u binom(2M,b). Write G_j and H_j for the number of ground and ordinary gap ends with length at least j. These are endpoint counts, not gap counts. Set q=δ/M and P_i=Pr(exactly i ground reads at one site).

The exact one-site failure probabilities are
```
o = (1−q) q^(u−1) P_0
g = q^u (1−P_0) + u(1−q) q^(u−1) P_2.
```
Here P_0=(2M−b)_2/(2M)_2 and P_2=(b)_2/(2M)_2, with falling factorial notation. The rejected fraction is
```
H_1 o + G_1 g + (H_2 A + G_2 B)/(16 M^(2u−3))
             + O_(u,δ)(M^(−2u+2)),
A = (u−1) δ [δ(δ−1)]^(u−2),
B = binom(u,2){2 δ [δ(δ−1)]^(u−2)
                    +(u−2) δ^3 [δ(δ−1)]^(u−3)}.
```
Use the usual empty-product convention when u=3 and δ=1. Error is uniform in the cyclic layout. This does not assert that these four layout statistics determine the exact count at deficit two.

## Proof

For an ordinary endpoint v the prefix increment at a site is u−1−λ_without_v−e_v+m, where e_v is its own bought contact and m is the number bought at ground. For ground the increment is u−λ−m, where λ counts all omissions. The one-site formulas follow; ordinary failure requires its contact only, with m=0, while ground failure requires either no ordinary contacts and m≥1 or exactly one and m=2.

A failing length L needs at least (u−2)L+1 distinct row-site omission flags, by the cited prefix bounds. The probability of k prescribed flags is O_(u,δ)(M^−k): a row with a prescribed omissions contributes (δ)_a/(M)_a. There are only boundedly many candidate prefixes in the theorem. Thus L≥3 is in the stated error. Two singleton failures at different sites are likewise in the error. At one site, different endpoint singleton failures are mutually exclusive.

Count length-two failures that do not fail at their own first site. To reach the minimum 2u−3 omissions, ordinary v must buy both its own contacts and neither ground lift at either site. There are two present ordinary contacts at the first site and one at the last. Of the u−1 other rows, one omits only the last and the others omit both. This yields A. At ground both sites must buy both lifts. Again two ordinary contacts are present at the first site and one at the last. The last contact is either among the first pair (two choices), or outside it (u−2 choices). These cases give B. Any specified two-site ground pattern of these kinds has probability 1/16+O(1/M), since b=M+O(1). This is the origin of the factor 16.

No such minimal length-two event coincides with a singleton failure on its two sites: at its initial site the tested cut is balanced, and its terminal site can only be tested from the other end when the gap has length two. For an ordinary event the lone contact at the terminal site is the original tested endpoint (not the opposite endpoint), and no ground lift is bought. For a ground event the opposite ordinary endpoint cannot fail with two ground lifts bought. Two minimal length-two events on the same unordered pair would have to be opposite-end reads and would reverse the pattern of two contacts followed by one. Distinct overlapping events on different supports require at least one further omission flag because every site in a minimal two-site event carries ≥1 flag. All relevant intersections are therefore in the error, as are any nonminimal two-site events. This proves the expansion.

Historical transfers: [carry-free Zeckendorf board ranks](https://github.com/eliottcassidy2000/math/commit/80b6a2b6dbd7749e35928d523b1d81670f617789) suggest keeping named missing marks until extraction; [Paley power-root multiplier symmetry](https://github.com/eliottcassidy2000/math/commit/d8ca3f79f82410c9cb33f081cc5666f3b909f997) suggests retaining the action at a common support instead of assuming independence; [middle-label repair at adjacent square-sum seams](https://github.com/eliottcassidy2000/math/commit/e4135c036a402de933ec8a09f52d11634aacb7f6) suggests comparing shared vs distinct sites before adding local counts.
