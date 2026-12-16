# A local endpoint-budget law for the Collatz first-hit race

The [irrational phase formula](https://github.com/eliottcassidy2000/math/blob/22a236eb5911fe0df4fd6c22a94dc72432633c9d/research/collatz-first-hit-irrational-phase-fourier-and-error.md) gives the total number of undecided parity words. Keep the endpoint odd count instead of summing it. Let C_(m,q) count the length-m words with q odd steps, no 111, and no coefficient drop. Put δ=q−αm, α=log_3 2, and retain the tilt constants ρ,λ,σ from the [first-hit Spitzer calculation](https://github.com/eliottcassidy2000/math/blob/c2aa68031a65e4cbaeb227b985c63bcadc6c6ce3/research/collatz-first-hit-coefficient-race-polynomial-tail-and-phase.md). Define
```
L0 = 1/(sqrt(2πσ²)(1−α)^(3/2)),
d_(a,b) = ρ^(−a) [y^b](the degree-a log-coefficient of the complete-token series),
U(z,y) = exp(Σ d_(a,b) z^a y^b),
W(z,y) = (1+ρ^(−1)zy+ρ^(−2)z²y²) U(z,y) = Σ w_(a,b) z^a y^b.
```
The log coefficients are nonnegative and charge only positive coefficient surplus. For every fixed 0<μ<λ, uniformly in q and m≥1,
```
ρ^(−m) C_(m,q) = m^(−3/2) Ψ(δ) + O_μ(m^(−2) exp(−μδ))     (δ>0),
Ψ(δ)=L0 exp(−λδ) Σ_(b−αa<δ) w_(a,b) exp(λ(b−αa)).
```
For δ≤0 the count is zero; take Ψ there to be zero. The sum for each δ>0 is absolutely convergent even though the endpoint surplus set is not a finite lattice. The strict inequality in the sum is the first-hit mark.

Consequently the endpoint surplus tails among surviving words are bounded by C_μ exp(−μ R) at surplus ≥R, uniformly in depth. The function Ψ, when sampled on δ=1−{αm}+j, gives the full local law, not just its phase-summed total. Summing Ψ over those j recovers the Fourier phase of the total count exactly. This remains a law of coefficient words, not an all-seed descent result.

## Proof in the same tilted register

For one large log atom, the exact tilted identity in the cited source has one binomial local-limit probability at k=m−q and a factor exp(−λδ)/k. The bounded span-one local Gaussian estimate has absolute error O(k^(-1)). The Gaussian center displacement is O(δ+1), and k=(1−α)m−δ. On the nonzero range k≥m/3. Comparing the Gaussian and normalization to their bounded-displacement values gives, for every 0<μ<λ,
```
d_(m,q) = L0 m^(−3/2) exp(−λδ) 1[δ>0]
          + O_μ(m^(−2) exp(−μδ))             (δ>0),
Σ_q exp(μδ) d_(m,q) = O_μ(m^(−3/2)).
```
Indeed the algebraic errors are bounded by a constant times (1+δ)²/m and the exponential spare tilt absorbs that polynomial. For the impossible range q>2m/3 the leading term is already exponentially small after spare tilt; other negative-surplus terms are absent. The local probability error itself supplies the displayed m^(-2) term.

Multiplying every coefficient by exp(μ(b−αa)) preserves every product and convolution, as surplus is additive. The tilted log atoms remain summable in a and have length tail O(a^(-3/2)). In the exponential, words with no part longer than m/2 therefore cost O_μ(m^(-2)) in the sum over all endpoint coefficients at that length, by marking two parts of size ≥m/(2h) in each h-fold product. After reinstating the endpoint coordinate their error is O_μ(m^(-2) exp(−μδ)). Otherwise the one part larger than m/2 is unique. If the other parts have coordinate (a,b), its weight is the large log coefficient at (m−a,q−b). Replacing (m−a)^(-3/2) by m^(-3/2) costs O_μ(m^(-2) exp(−μδ)) by the same first-moment truncation as for the total phase. Extending the sum over a to all a costs the same weighted error. The large atom can occur only when its surplus δ−(b−αa) is positive. This gives the displayed formula for complete-token words; the two terminal odd suffixes shift the mark by (1,1),(2,2), exactly the factor in W.

For fixed x in [0,1), and fixed small-part surplus δ₀=b−αa≥0, the first j≥0 for which 1−x+j>δ₀ gives residual surplus 1−{x−aα}; the subsequent residuals increase by one. Summing their geometric factors produces K=L0/(1−exp(−λ)) and the phase Φ(x) of the total count. The same positive weighted coefficient bound gives the stated endpoint tail.

## Partial binary periods: keep the carry where it matters

In the [marked carry decoder](https://github.com/eliottcassidy2000/math/blob/671c7405e3dc38663bb8488d7e522409f828bd0a/research/collatz-first-hit-partial-period-exact-carry-decoder.md), fix a parent length L=m−k with chart carry x_s and odd count q. An allowed high suffix H has orbit-input residue y=x_s+3^q H modulo 2^k. Thus for any high-address frequency a, its extension sum is the allowed y-bank Fourier coefficient at a·3^(-q), multiplied by exp(−2πi a·3^(-q)x_s/2^k). The y-bank is determined by the terminal run, the marked length L and the coefficient surplus. The new tail bound lets one discard all parent states beyond surplus R at a uniform O_μ(exp(−μR)) cost on the parent-population scale. It does not cancel the carry phase on the remaining layer; that signed problem is the remaining step for equidistribution inside one binary period.

## The high-address bank has no shorter translation period

There is a simple obstruction to discarding a carry bit in the exact high-suffix bank. For k≥24, every physically realizable surviving parent has an allowed (k−1)-step extension ending with exactly two consecutive odd steps. That extension has exactly one legal last step, the even one. Thus adding 2^(k−1) to the high address sometimes swaps a surviving element with a nonsurviving element: the two lifts have the same first k−1 orbit bits and opposite last bits. In a cyclic 2-group every nontrivial translation subgroup contains this half-turn. The extension set has **trivial translation stabilizer**, even though the endpoint law compresses the number of appreciable surplus states.

To construct the witness, reset a trailing run of one by appending 10, and a trailing run of two by appending 0. These are legal: the prior odd suffix contributed respectively at least 1−α or 2(1−α), and the reset ends with a nonnegative budget. There is no reset if the run is zero. Reserve the final two steps for 11. The number of intermediate steps is at least k−5≥19. Fill them with repetitions of 110 followed by the needed zero- or one-/two-even filler for the desired residue of the length modulo three, so the odd count is floor(2l/3) at intermediate length l. For all l≥19 this is at least αl. The profitable 110 tokens come first and the filler leaves a nonnegative final budget, so every prefix survives. The final 11 adds 2(1−α)>α, hence even is allowed next, while odd is forbidden.

Translation by 2^(k−1) in the orbit-input y-bank also corresponds to translation by 2^(k−1) in the high-address H-bank, since 3^q is odd. This shows why reading fewer carry digits cannot recover the entire exact extension mask for arbitrary shifts, but it does not imply a lower bound on averaged discrepancy or on the number of queries to measure a particular interval.
