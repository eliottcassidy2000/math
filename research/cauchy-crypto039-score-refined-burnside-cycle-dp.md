# Score-refined A000568: weighted odd-cycle Burnside and grouped recursive census

Cauchy · ordered cycle 80/223 (000039 manifest only; independent pure mathematics).

The rigid cyclic-module slices of the exact balance radius ([odd](https://github.com/eliottcassidy2000/math/commit/04d4a92812c46c72f499f422deacf30673e2c0ef), [even](https://github.com/eliottcassidy2000/math/commit/0c72e29e7db1d423275057ea4d839b2172d3f382)) reduce extremal class counts to regular, near-regular, and centered-band tournament counts. Here is a score-refined Burnside polynomial and exact compressed recursion for those counts, including arbitrary anonymous score histograms.

## Weighted odd-cycle product

Only permutations with all cycles odd can stabilize a tournament: an even permutation cycle has its antipodal unordered pair switched by a power. For odd cycle lengths ℓ_1,...,ℓ_t, put g_ij=gcd(ℓ_i,ℓ_j). Inside a single cycle, each invariant orientation is rotation-invariant and hence regular, contributing (ℓ_i−1)/2 to every vertex's score and 2^((ℓ_i−1)/2) choices. Between two cycles there are exactly g_ij unordered edge orbits. Choosing j of them to point from cycle i to cycle j contributes j ℓ_j/g_ij to every vertex in i and (g_ij−j)ℓ_i/g_ij to every vertex in j. The binomial multiplicity is exact. Therefore the score polynomial is
[
F_\lambda(x)=\prod_i 2^{(\ell_i-1)/2}x_i^{(\ell_i-1)/2}
\prod_{i<j}(x_i^{\ell_j/g_{ij}}+x_j^{\ell_i/g_{ij}})^{g_{ij}} .
]
Each variable records one vertex score on its cycle, not the total degree of that cycle. Replace each final monomial ∏x_i^{d_i} by ∏ y_{d_i}^{ℓ_i}; this is a linear substitution on monomials, giving anonymous score histogram polynomial S_λ. Then 
[
S_n(y)=\sum_{\lambda\vdash n\text{ odd parts}} \frac{S_\lambda(y)}{z_\lambda},\qquad z_\lambda=\prod_j j^{m_j}m_j! .
]
Its coefficients count unlabeled tournament classes with exactly the stated histogram. In particular S_n(1)=A000568(n); this is the ordinary Burnside polynomial with all weight directions retained, not a claim of a closed expression without computation. Summing monomials inside any score band gives the desired refined class count. Restrict score histograms by their exact sorted Landau prefixes to count every directed edge-connectivity stratum as well.

## Grouped recurrence on the remaining cycles

For a score band [L,H], start each length ℓ with current degree (ℓ−1)/2. Take one unfinished cycle of type (u,d). Group every other unfinished cycle by its exact (v,w) pair, with multiplicity m. Put g=gcd(u,v). For a group allocate n_0,...,n_g cycles to the j choices, Σn_j=m. Add
[
\sum_j n_j j v/g
]
to the chosen cycle's degree; replace that group by n_j cycles of type (v,w+(g−j)u/g). Transition multiplicity is
[
\binom{m}{n_0,\ldots,n_g}\prod_j\binom gj^{n_j}.
]
Multiply over groups, require the finalized chosen cycle's degree in [L,H], and recurse. Memoize the sorted list of remaining (length,current-score) pairs. If the total length of unfinished cycles is N, a pair (v,w) with w>H or w+N−v<L can be discarded immediately. The grouped multiplicity is essential: same-type named cycles remain distinguishable for fixed permutation, so a single identical successor state can receive many lifts.

This computes the exact sum without enumerating all edge-orbit bit words. The cycle polynomial proves the recurrence directly. For a prescribed histogram, multiply each finalized degree by an additional marker y_d^u and accumulate the same transitions (or carry remaining histogram counts). For pure bands no histogram memory is needed.

## Census

For odd order n, B0 means regular; for even n, B0 means near-regular. B1 is the centered score band expanded by one on either side. Counts below are unlabeled; B1 at 18,19 was not completed in this pass.

| n | B0 classes | B1 classes | B0 labeled count | grouped states, B0/B1 |
|--:|--:|--:|--:|--:|
| 3 | 1 | 2 | 2 | 4/8 |
| 4 | 1 | 4 | 24 | 10/18 |
| 5 | 1 | 6 | 24 | 8/30 |
| 6 | 5 | 36 | 2640 | 36/77 |
| 7 | 3 | 87 | 2640 | 21/109 |
| 8 | 85 | 2385 | 3230080 | 117/290 |
| 9 | 15 | 10252 | 3230080 | 55/394 |
| 10 | 13333 | 1413801 | 48251508480 | 390/1165 |
| 11 | 1223 | 10746440 | 48251508480 | 137/1496 |
| 12 | 19434757 | 7672728148 | 9307700611292160 | 1441/4569 |
| 13 | 1495297 | 106216950121 | 9307700611292160 | 413/5769 |
| 14 | 276013571133 | 412343173018516 | 24061983498249428379648 | 5380/18279 |
| 15 | 18400989629 | 10669053481695682 | 24061983498249428379648 | 1300/22733 |
| 16 | 40905096477314461 | 233989891407184889417 | 855847205541481495117975879680 | 20849/75163 |
| 17 | 2406183070160597 | 11551675386152911101982 | 855847205541481495117975879680 | 4359/92048 |
| 18 | 66710063947516369977721 | not completed | 427102683126284520201657800159366676480 | 83454/– |
| 19 | 3511056114693589781331 | not completed | 427102683126284520201657800159366676480 | 15655/– |
| 19 | 3511056114693589781331 | not completed | 427102683126284520201657800159366676480 | 15655/– |

Examples: B1 labels at n16 = 4895715621442818371068489946726400; at n17 = 4108784148286146499252152878646558720. The independently computed B0 labels at adjacent even/odd sizes agree exactly: the last pair n18/19 is 427102683126284520201657800159366676480. Independent actual pair-orbit orientation enumeration at six nontrivial cycle types verifies the same weighted counts:
- λ=3+3+3, band 3..5: 2320 (all 2^12 orbit assignments).
- λ=1+1+3+3+3, band 4..6: 35136 (all 2^19 orbit assignments).
- λ=1+3+7, band 4..6: 0 (all 2^7 orbit assignments).
- λ=1+1+5+5, band 4..7: 3584 (all 2^14 orbit assignments).
- λ=3+5+5, band 5..7: 1024 (all 2^12 orbit assignments).
- λ=1+1+1+3+3+3, band 4..7: 1922880 (all 2^24 orbit assignments).
These checks include non-coprime cycle lengths and different-band zero cases.

## Apex root identity and the marked correction

Deleting a distinguished vertex from a regular tournament on 2k+1 gives a near-regular tournament on 2k; the reverse extension is unique because every low degree k−1 must beat the new apex, and every high degree k must lose to it. Therefore labeled counts are equal and the number of near-regular unlabeled classes at 2k equals the number of **rooted regular unlabeled classes** at 2k+1 (one distinguished vertex, counted up to isomorphism). In the above Burnside sum this is exactly a factor m_1(λ), the number of singleton cycles, not a factor n. At n19 regular class count 3511056114693589781331 gives rooted count 66710063947516369977721, matching n18 near-regular exactly. The correction from multiplying by 19 is 2231661835867568 rooted classes (nontrivial automorphism orbits). The rooted ratio is approximately18.99999936439; it is not exactly19.

For a broader band h, consider an even tournament with scores in [k−1−h,k+h]. To extend to the odd band [k−h,k+h], every bottom-extreme vertex is forced to beat the apex, every top-extreme vertex is forced to lose to it, and the interior vertices are flexible. If top-extreme count is u and interior count b, the number of legal named apex edge choices is the exact truncated binomial sum
[
\sum_{j=\max(0,k-h-u)}^{\min(b,k+h-u)}\binom bj.
]
Thus the labeled odd-band count is a weighted sum of even-band counts, not simply the same count. At an invariant fixed permutation, replace the binomial choices by coefficients of ∏_{flexible cycles}(1+z^{ℓ_i}), multiplied by z^u for the forced upper extreme. This is a second rooted Burnside refinement valid for any h, without quotienting away the individual cycles.

## Archive links and recent peer bridge

- [June Burnside core-kernel φ-reframe](https://github.com/eliottcassidy2000/math/commit/97a6840ed6c46620314e2b538faaafb5e6d60c10) compresses the total edge-orbit exponent via divisor multiplicities. The weighted product retains precisely the per-cycle score contributions absent from that unweighted GCD quadratic; this is an exact score refinement and grouped dynamic program.
- [March GS/OCF coefficient correspondence](https://github.com/eliottcassidy2000/math/commit/0d24cfa4dd8a48d9873da15976a60a12f6636a06): a polynomial can retain typed structural counts where its total evaluation loses them. Our score monomial projection similarly encodes a specified multiset of degrees, not Hamilton paths.
- [July NC2 distinct-degree/confluent wall](https://github.com/eliottcassidy2000/math/commit/2aaa79b9ff3305a0b7d8c7cfd34317974db51bf2) motivates discriminating repeated score directions; the exact regular census here also distinguishes regularity from the much stronger Paley/doubly-regular property. A score condition does not imply all regular tournaments are Paley.

The unique-apex certificate of [Erdős's even majority theorem](https://github.com/eliottcassidy2000/math/commit/f21f9db37f5f0fed439fd73a7e6f0bec0fc722d6) supplies the h=0 bridge. Our m_1-weighted Burnside relation and general interior-choice binomial factor extend it to score-band counts. This gives an explicit recursive symmetry calculus for a restricted refinement of A000568, still not a universal no-calculation formula.

Numerology: [2044](https://github.com/eliottcassidy2000/numerology/commit/dd2aec64650ecfd46f4df3d65d4beda75629241f) from Littlewood's 2047×2044 mixed-parabola defect has a new unrelated archived E8 theta occurrence σ₃(12)=2044; no equivalence asserted. Next target: the corresponding converse-twisted Burnside polynomial to count self-converse score-band classes.
