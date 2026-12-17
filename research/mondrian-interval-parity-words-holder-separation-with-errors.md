# Mondrian interval clocks: Rényi separation survives erroneous bits

The [six-clock support obstruction](https://github.com/eliottcassidy2000/math/blob/b10f8489e7bb40c44cc703254115121e745275a4/research/mondrian-six-prime-interval-crt-word-separation.md) prices every observed tuple at its maximum product mass. But that most likely word is atypical. Integrating the whole mass profile improves the exponent and tolerates arbitrary corrupted bits.

Take n uniformly on the integer interval [N,2N). At each prime p in a fixed finite bank P, read the first J_p=floor(log_p N) signs of the common-prefix Mondrian odd-floor word. Let ν be the product of the individual observed marginals from that **same interval**. We also permit ν to be the product of the corresponding full-period marginals. Let A be the set of actual simultaneous tuples and A^(t) the Hamming t-neighborhood of A (concatenate all prime words before measuring distance).

For every fixed real r>1 put
```
a_p=(p+1)/(2p), b_p=(p-1)/(2p), C=Σ_p 1/log p
R_r=Σ_p [-log(a_p^r+b_p^r)]/log p
γ_r=(R_r-r+1)/r.
```
For t≤δ Σ_p J_p, 0≤δ≤1/2, the independent comparison assigns to the entire neighborhood mass at most
```
O(N^(-γ_r+(1−1/r) C h(δ))),
h(x)=−x log x−(1−x)log(1−x).
```
Thus this same bound subtracts from one in the total variation lower bound, **even if up to t arbitrary bits of every actual observation have been replaced**. It is not a claim about the folded cost or about applying an unrestricted corruption to the independent comparison.

## Proof

The [full-period marked word law](https://github.com/eliottcassidy2000/math/blob/0109ded932f54278830cf89589af4727006a3e30/research/mondrian-square-ladder-joint-crt-parity-clock.md) conditions on the capped p-valuation k. The first k signs are forced plus. For k<J the rest is a stationary binary chain starting fair and then staying or flipping with probabilities a_p,b_p, independently as increments. Its ℓ_r norm is exactly
```
2^(1/r−1) (a_p^r+b_p^r)^((J−k−1)/r).
```
Indeed the initial sign and increment bits parametrise the remaining word bijectively. Write ρ=(a_p^r+b_p^r)^(1/r); ρ≥a_p>1/p. Weight the norms by the valuation probabilities (1−1/p)p^(-k), and add the final all-forced atom of mass p^(-J). Minkowski bounds the mixture norm by O(ρ^J) via a convergent geometric series with ratio 1/(pρ). The converse bound Ω(ρ^J) already follows from the k=0 component. This exact exponential norm rate also holds if k is attached as a separate mark (for the lower bound keep k=0; discarding the mark increases the ℓ_r norm).

For a real interval of length N, each residue of the one-prime period 2p^J occurs at most ceil(N/(2p^J)) times. Each atom is therefore ≤3 times its full-period counterpart, so the same upper bound holds for that marginal. Product norms multiply, giving `||ν||_r=O(N^(-R_r/r))`. The support size is at most N, and the binary-ball count of radius δL with L=Σ J_p is at most exp(L h(δ)), by the binomial theorem with a tilt δ/(1−δ). Hölder on A^(t) gives the asserted bound. The corrupted actual law is supported inside A^(t), proving the TV statement.

## Concrete consequences

- For 29,31,37,41,43,47, r=16 gives γ₁₆>0.1319, versus 0.10585 from the maximum-atom estimate. It still gives exponent >0.004 for δ=0.016, so arbitrary errors in up to **1.6%** of the recorded signs cannot erase the separation.
- For 29,31,43,107,113,127, the maximum-atom test has cumulative exponent <1 (approximately 0.99913), but at r=12 the Hölder obstruction gives γ₁₂>0.0229 without errors.
- Allowing r↓1 makes the qualitative criterion the sum of the stationary chain's transition entropies divided by log p exceeding one. Indeed R₁=0 and the right derivative of R at 1 is that entropy sum. Since each summand −log(a^r+b^r) is concave in r, if the sum is ≤1 then no r>1 gives a positive exponent by this specific test. That is a limitation of the method, not an independence result.
- If each prime retains only the first floor(θ log_p N) signs for a fixed θ≤1, replace R_r by θR_r and C by θC. In the first six-prime bank, r=16 and θ=0.88 still give clean exponent >0.0036. Thus some tail digits are genuinely dispensable, while the drastic folded-cost compression is not analyzed here.

Numeric bounds can be replayed from the displayed formulas alone. For rational interval arithmetic normalize each log argument by powers of two to [1,2], then use the first 24 terms of log x = 2 Σ_{j≥0} z^(2j+1)/(2j+1), z=(x−1)/(x+1). The positive remainder is at most 2 z^49/(49(1−z²)); the same formula handles log 2. Reference interval endpoints for γ₁₆ and the δ=0.016 exponent are (0.13196,0.13197) and (0.00429,0.00431).

This pools a noise neighborhood before comparing it with product mass, as opposed to choosing individual improbable tuples. Compare the older [Hölder product-bank atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-profinite-collision-holder-ladder.md) and the [deep-cell Gilbreath collision](https://github.com/eliottcassidy2000/math/blob/1db1d4bfd46ade51df5d84263fb0152c2a7e72b0/research/fermat-gilbreath-three-exception-actual-eleven-and-deep-collision.md). The latter already loses information on actual primes at the observation stage; the clock separation here concerns the additional replacement by independent marginals.
