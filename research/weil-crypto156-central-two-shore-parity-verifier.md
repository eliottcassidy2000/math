# Exact central two-shore randomized parity verifier (directory 156)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000156-ma-not-fixed-polynomial-size/README.md) motivates one-sided randomized checking. The theorem here is a finite syndrome verifier, not MA circuit complexity.

For a nonzero binary degree syndrome S on K_n, |S|=2j is even. Checking the parity on cut δ(U) detects it iff |S∩U| is odd. The peer's [score-cycle two-shore minimax](https://github.com/eliottcassidy2000/math/blob/796aee3c38dde6874b2eb031598cf68dc87c0e91/research/shannon-crypto-notes-204-score-cycle-two-shore-test-minimax.md) optimized the star/two-site small-budget mixture. Here we solve the analogous two-size optimization at the **central** (large-budget) end, for all even n, and give the exact central fixed-size contrast in odd orders.

For uniform k-set U let bias b_k(s)=E(-1)^|S∩U|, so rejection=(1−b_k(s))/2. The Krawtchouk duality
 b_k(s)=[z^s](1−z)^k(1+z)^(n−k)/C(n,s)
comes from the symmetric intersection law of a random k-set and s-set. Since every even syndrome is attainable on connected graphs, worst-case rejection is exactly one half minus half the maximum over nonzero even s.

## Even orders: optimal mixture of two central sizes

Put n=2h≥6, choose |U|=h with probability 1−λ and h−1 with probability λ. Write
             R_j=C(h,j)/C(n,2j),  R_2=3/[(n−1)(n−3)].
The two generating functions are (1−z²)^h and (1−z²)^(h−1)(1+z)^2. Extract coefficient 2j, using C(h−1,j)−C(h−1,j−1)=(1−2j/h)C(h,j). Therefore the mixed bias is
                   b(2j)=(-1)^j R_j(1−4jλ/n).                 (1)

**Theorem.** Among mixtures of these two sizes the exact optimal λ, and corresponding maximum bias, are:
```
n≡0 mod4, n≥8:
  λ*= n²/(2n²−10n+36)
  B*=R₂(1−8λ*/n)
n≡2 mod4, n≥6:
  λ*=(1+R₂)/(2+8R₂/n)
  B*=R₂(1−8λ*/n)
```
Optimal worst-case rejection is (1−B*)/2. It is 1/2−Θ(n⁻²) rather than the Θ(1/n) deficit of a single central odd-size check (or total blindness if its size is even). The optimum here is over the two specified sizes only, not all cuts of the same or lower wire budget.

Proof. R_j is symmetric j↔h−j and its ratio R_(j+1)/R_j=(2j+1)/(n−2j−1) decreases R_j to the center and then increases. In particular R_j≤R_2 for 2≤j≤h−2. For λ≥1/2 and n≥8, the absolute factor |1−4jλ/n| on that interior interval is at most 1−8λ/n: check both endpoints, using λ≤1. Thus all interior biases in (1) are bounded by b(4)=R_2(1−8λ/n), with equality at j=2. The remaining j=1 bias is nonpositive. If h is even, at j=h−1 the bias is [(2−4/n)λ−1]/(n−1), increasing, while b(4) decreases; their intersection gives λ*=n²/(2n²−10n+36). It lies in [1/2,1] and the last endpoint j=h has b(n)=1−2λ*≤0. Therefore no other bias exceeds the intersection, which is also a lower bound on the minimax maximum for any λ.

If h is odd, b(n)=−1+2λ increases; its intersection with b(4) gives λ*=(1+R_2)/(2+8R_2/n), again ≥1/2. At j=h−1 the bias is [1−(2−4/n)λ]/(n−1), which at λ=1/2 is 2/[n(n−1)]≤b(4) for n≥6 and decreases at least as fast for n≥10. Thus it does not exceed the intersection. For n=6, j=2 itself equals h−1 and the same formula works directly; there are no other positive interior candidates. This proves the minimax claim. At n=4 the two sizes are 2 and1: direct d=2,4 gives λ*=4/7, B*=−1/7, rejection4/7. This is the uniform mixture of the seven nonzero cut characters.

Examples: n6, λ*=9/17, B*=1/17; n8, λ*=16/21, B*=1/49; n10, λ*=55/107, B*=3/107. These biases differ despite the same central-layer mechanism.

## Odd orders: exact central fixed-size verifier

For n=2h+1≥3, k=h or h+1 (the complementary cuts are identical tests for even syndromes). The generating function (1−z²)^h(1+z) gives
                b(2j)=(-1)^j C(h,j)/C(2h+1,2j).
The absolute ratios across j=1,...,h are symmetric j↔h+1−j and decrease toward the middle, since the consecutive ratio is (2j+1)/(2h+1−2j). If h is even, max positive bias is 1/n at j=h; if h is odd≥3, endpoints are negative and the maximum positive bias is 3/[n(n−2)] at j=2 or h−1. For n=3 only j=1 occurs, bias −1/3, rejection2/3. Thus an odd tournament of order 3 mod4 (n≥7) already achieves the central order-n^-2 deficit with one cut size, whereas order 1 mod4 has a larger order-n^-1 deficit. This is an exact parity-syndrome effect, not an actual cyclic triangle distribution assertion.

Even n≡2 mod4 with single central odd k=h has worst bias 1/(n−1). Even n≡0 mod4 with single adjacent odd k=h−1 has worst bias (n−4)/(n(n−1)); its absolute factor (1−2j/h) decreases along the first half of the symmetric R_j sequence, which proves the maximum occurs nearest an endpoint. The two-size mixture above evades both first-edge biases at once. A central even k is blind to all-ones syndrome.

Independent exact rational check at even n=6,8,...,100: verify the proposed minimax bias against all nonzero even syndromes using integer binomial cross multiplication, 1,272 comparisons. The closed intersection equations establish optimality without numerical extrapolation.

## Archive joins

- [Balanced odd-block Krawtchouk projection](https://github.com/eliottcassidy2000/math/blob/796aee3c38dde6874b2eb031598cf68dc87c0e91/research/littlewood-crypto-cycle-188-balanced-odd-block-projection.md): Krawtchouk coefficients determine loss under fixed-cardinality conditioning. Here exact companion central slices cancel leading syndrome biases and retain the next quartic scale.
- [Parity-layer two-extra sharp balance](https://github.com/eliottcassidy2000/math/blob/796aee3c38dde6874b2eb031598cf68dc87c0e91/research/parity-layer-two-extra-sharp-balance-threshold.md): an additional two ports can change simultaneous parity coverage. Our d=2 versus d=4 active constraints give a related boundary switch in a different finite verifier.
- [Triangle mod-four named degree cut clock](https://github.com/eliottcassidy2000/math/blob/796aee3c38dde6874b2eb031598cf68dc87c0e91/research/hadamard-triangle-mod-four-named-degree-parity-cut-clock.md): named parity shore keeps exact residue phase. Here n mod4 decides which high-weight syndrome acts as the competing maximizer.
- Peer [score-cycle two-shore minimax](https://github.com/eliottcassidy2000/math/blob/796aee3c38dde6874b2eb031598cf68dc87c0e91/research/shannon-crypto-notes-204-score-cycle-two-shore-test-minimax.md) establishes the low-budget 1/2-site case and general LP. The present calculation is the high-budget adjacent-central-size analogue; peer [odd/even canonical switching split](https://github.com/eliottcassidy2000/math/commit/169a9a341b3546e1a45fc1b22ba6e09190eb8752) reflects the same actual parity-label geometry at another observable.

No MA lower bound, proof of polynomial hierarchy noncollapse, or arbitrary-budget minimax optimum is claimed.
