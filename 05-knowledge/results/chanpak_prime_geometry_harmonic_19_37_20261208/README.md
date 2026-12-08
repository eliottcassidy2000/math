# Prime geometry at 19 and 37, and an exact harmonic target-covering test

[Chan–Pak](https://arxiv.org/abs/2308.10214) remains open. This packet gives one all-height physical ray, a sharp obstruction to lifting it within the same simple tournament class, and a harmonic construction target that would suffice for full coverage. It joins the [19–20–21 aliquot inverse](../nineteen_twenty_twentyone_aliquot_tournament_20261208/README.md), [the dyadic sandwich wheel](../simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md), [reciprocal simplex slots](../dyadic_simplex_rank_splits_20261207/README.md), and the [affine-source Fourier tests](../fourier_compression_selector_20261207/README.md).

## 1. The 19→37 arithmetic arrow has literal tournament witnesses at every height

Put p_k=1+18·2^k. This is not a claim that these heights are all prime. It is the signed-doubling ray 19,37,73,145,289,…, and the fixed 3 occurs in both its norm geometry and the tournament construction:
    p_(2j)=1+2(3·2^j)²,    p_(2j+1)=1+(6·2^j)².
The two subsequences use norms in Z[√−2] and Z[i], respectively. A prime factor in the even subsequence sees −2 as a square; one in the odd subsequence sees −1 as a square. Consequently the first two points really are 19=1+2·3² and 37=1+6², not two arbitrary primes rounded to a common scale. In either norm plane increasing j doubles the imaginary leg, so the outgoing angle tends to π/2, with angular distance O(2^−j); this is concentration along a ray, not angular equidistribution. The connection to `2,4,8` is the previously separated dyadic scaling and finite-wheel admissibility, not a prime-generating rule.

For a tournament on one apex and a transitive chain, let w give the chain contacts, with 0 meaning apex beats that vertex and 1 meaning it beats the apex. Its exact count is
    H(w)=1 + # adjacent 01 + Σ_(i<j; w_i=0,w_j=1) 2^(j−i−1).
To derive it, split a path at the apex into two increasing runs. If the last vertex before it lies after the first vertex following it in the chain, their positions j>i give the weighted sum. Noncrossing interior configurations use a contiguous junction 10. The two endpoint contributions are [first bit 0]+[last bit 1]; together with #10 this is 1+#01. This is the inherited one-apex model in [THM-4748](../../../01-canon/theorems/THM-4748-two-reversed-arcs-exact-path-counts-the-seven-mod-eight-lines-and-the-mersenne-side-three-arcs-from-transitivity.md), used here with a specific word.

Take w=00·1^(k+1)·01. Its path count is 1+9·2^(k+1)=p_k, so **every height is physically realized**. It is strong: the apex beats the first chain vertex and loses to the last, giving a spanning directed cycle. This constructs the entire ray with k+6 vertices. The existence of prime 19 and37, or of later primes on the ray, is not a premise.

## 2. A complete in-class rigidity calculation

Normalize a homogeneous growing one-run as U·1^r·V, r≥1, with U ending 0 and V starting 0 or empty (absorb neighboring 1's in the central run). Initial 1's and final 0's are irrelevant and may be discarded. Put
    L=Σ_(i in U, u_i=0) 2^(|U|−i),     B=Σ_(j in V, v_j=1) 2^(j−1).
Then H=L(1+B)·2^r+C, where C=H(U)+H(V)−L. Indeed the new 0→1 junction adds one; weighted pairs from U into the run give L(2^r−1); pairs from U into V give LB2^r. No other new term survives. Here L is odd and B is even. The trimmed words U,V are determined by their binary integers, so for a fixed odd slope A the complete intercept list comes from divisors L|A with B=A/L−1. If a zero-run grows instead, apply converse and reverse the chain.

| Normalized slope | Exact possible intercepts |
|---|---|
| 9 | 9, 1, −3 |
| 63 | 33, 17, 3, 1, −9, −61 |

Thus the physical ray with intercept 1 appears, but neither ±2 flank does within this fixed homogeneous-growth class. Likewise **7p_k=63·2^(k+1)+7 cannot belong to this class as an infinite ray**: +7 is absent. These statements concern a common growing architecture, not absence of any individual height. They extend to fixed one-apex contact words with run lengths nondecreasing integer-affine in k: after removing the inert end runs, the first zero and last one alone give H≥1+2^(length−2). If H is asymptotic to a constant times 2^k, the total productive degree of chain-length growth is at most one. At least one run must grow, so the model reduces to the classified single-run case.

The older small-feedback-arc theorem adds another uniform condition: for k≥2 the target 7p_k is 7 mod8 and its H+1 is 8(63·2^(k−2)+1). At k=2 its odd part is 1; later it is ≥127. Thus it is neither 15 nor on the inherited two-back-arc lines with H+1 of odd part 3 or 5. Any such realizer needs at least three reversed arcs in a best transitive frame. The k=2 value 511 is already realized by the Mersenne fan, so this is truly a complexity barrier for a class, not an impossibility.

As a second exploratory physical test, I enumerated all orders 6–10 consisting of a transitive spine and two arbitrary apices. With H=133 demanded at width one of a growing spine site, none of those hosts gives H=259 on its first uniform duplicate. At orders 6 through 10, the numbers of labelled contact words at count 133 were 0,4,68,164,260, using the fixed increasing spine on the first n−2 labels and named apices. This excludes that small two-apex route, not changes to the contact word between widths, larger starting contexts, or growing a different kind of site. The included replay for the main proofs does not depend on this exploratory search.

## 3. The exact 1/18+1/36 wheel, and its Fourier shadow

The order of 2 is 18 mod19 and 36 mod37. For example its half-order power is −1 at both primes, and its one-third-order powers are 7 and 26 respectively, neither one. It follows that the two primes remove these later exponent classes:

    19 divides p_k exactly at k≡0 mod18;
    37 divides p_k exactly at k≡1 mod36.

The exceptions at the first occurrence are the primes themselves. The two removal classes are **disjoint** (one even and one odd). Their exact combined density is 1/18+1/36=1/12. This is a second instance of the user's rank-12 equation, now as a literal sieve density, not a sphere theorem. Primes 5 and 17 remove k≡3 mod4 and k≡4 mod8; all four filters leave 40 of 72 classes (ignoring the two initial equality exceptions). The phase at 3 is fixed: every p_k is 1 mod9. This wheel is exact local information, not a positive prime-density proof.

For q=19 or37, over one full exponent cycle the value p_k is uniform on F_q except at 1. For e_q(x)=exp(2πix/q) the normalized Fourier coefficient is therefore −e_q(t)/(q−1) for every nonzero t. This is close to uniform but the tiny phases add coherently to make one point **exactly empty**. Two independent copies of that distribution would fill every residue by convolution, but the single common exponent clock does not provide independent choices, much less a physical additive composition. Modulo 19·37 the pair has only 36 possible exponent addresses, not 18·36. And each single arithmetic ray supplies only O(log X) absolute heights below X. Thus neither this local harmonic fit nor three independent copies of the sparse ray can cover all large integers.

## 4. Critical reciprocal slots can cover by complementary frequencies

At the budget 1/2+1/3+1/6=1, treat a slot of rank d as budget for a fraction 1/d of the binary positions, not an assertion about simplex denominations. One fixed residue class modulo 2 and one modulo 3 necessarily overlap by CRT, so the naive interpretation “let each slot take every d-th position” cannot be a disjoint tiling. The repair is to work modulo six and give
    A: residues {0,2,4},    B: {1,3},    C: {5}
of the bit index to the three slots. On L bits let each channel choose arbitrary zeros/ones at its owned positions only. The three sums then give each integer in [0,2^L) exactly once, without carries. On the frequency side a bit j contributes (1+exp(2πi t·2^j/2^L))/2. For each nonzero t the unique bit j=L−1−v₂(t) kills that character, so the three Fourier transforms multiply to zero there. The equation (1/18+1/36=1/12) can do exactly the same thing **within** a rank-12 bit stream: among positions 0,12,24 mod36 give two to one channel and the third to the other. This preserves actual convolution, not just growth exponent. The {2,4,8} subcritical setup can own 7 of every 8 positions; the untouched bit class leaves a full deficit no matter how large the board grows.

A concrete sufficient next theorem for Chan–Pak is to implement those three complementary address channels by **compatible marked tournament interfaces**, with exact absolute output B₀+2(x_A+x_B+x_C), one fixed odd B₀≥23, all sufficiently long depths, and a finite certified prefix below B₀. The address itself chooses the three disjoint words. No primality needed. More flexibly, with exact additive physical gluing, choose modulus M larger than the span of the summed interval and put the prescribed scalar target in that interval. For normalized channel measures μ_i the condition
    Σ_(t≠0) |μ̂_A(t) μ̂_B(t) μ̂_C(t)| < 1
implies all allowed residues have positive mass by Fourier inversion; in an alias-free interval this places the exact target. A usable sufficient estimate is ||μ̂_A μ̂_B||_(2,nonzero) ||μ̂_C||_(2,nonzero)<1. These tests apply only after the physical independence and the absolute baseline have been certified. The new one-apex obstruction says not to try to obtain the required carry and readout merely by pumping the same homogeneous run on the 19 side. The constructive task is to keep the three signed readouts stable under actual gluing, or to find a different geometry that makes all nontrivial frequencies cancel after conditioning on the actual named ports.

Run node check.js for the ordinary physical ray, the exact normalized intercept tables, the local prime phases, and the complementary-digit identity through twelve bits.
