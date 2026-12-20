# Adaptivity does not improve the active-sheet fine-clock TV

For the shifted staircase uniform geodesic at independent binomial time, let the log-odds under the two hypotheses be λ₁/m and λ₂/m, with distinct fixed λ₁,λ₂. Suppose a strategy may read at most q active-parity lengths, selecting each next name from its transcript (and using independent randomization). For q→∞, q=o(m), the supremum of transcript TV is

```
(1+o(1)) |λ₂−λ₁|/(π sqrt(2π)) · sqrt(log q/m).
```

The q longest active lengths attain this, by [the fixed-bank edge law](https://github.com/eliottcassidy2000/math/blob/08a43d96f8fb40967bc4b9f252b5a045413f297c/research/gilbreath-staircase-fine-clock-exact-edge-bank-tv.md). This does not bound adaptive reads that mix the two parity sheets.

## Reduce the entire sheet before choosing the names

At either fixed clock the active-sheet law is TV-close to the product with its actual marginals, by the [determinantal product comparison](https://github.com/eliottcassidy2000/math/blob/4e62659ce672f299751a716533da793e13233cac/research/euler-staircase-critical-parity-tv-gaussian-profile.md). The [uniform oscillator envelope](https://github.com/eliottcassidy2000/math/blob/9c2cec2be623889685bbaa246efcccc1543b7fc2/research/gilbreath-staircase-full-clock-linear-named-read-budget.md) gives max absolute bias O(m^(-1/2)) and sum of squared biases O(log(m)/m). Thus the full-sheet product error is O(m^(-3/4) sqrt(log m)) = o(sqrt(log q/m)). Applying any decision tree to a complete sheet is data processing, so this error is uniform over strategies, with no conditioning cost along rare transcripts.

## A named adaptive bank can borrow the weakest sensor that suffices

In the product model, write p_(i,h) for the probability of a one at name i under hypothesis h. Order the hypotheses by λ so Δ_i=p_(i,2)−p_(i,1)≥0. Write ε=max_i |(p_(i,1)+p_(i,2))/2−1/2|=O(m^(-1/2)). Put b_i=Δ_i/(1−2ε). A symmetric sensor with probabilities (1−b)/2 and (1+b)/2 can simulate name i whenever b≥b_i: upon reading its bit y, produce one with probability

```
(p_(i,1)+p_(i,2))/2 + (Δ_i/b)(y−1/2).
```

The zero-contrast case can just use a hypothesis-independent fresh bit. Stock independent symmetric sensors with the q largest b_i. For each requested distinct name, spend the weakest unused sensor of strength at least b_i. This greedy rule never runs out. For any sequence of ≤q distinct names, the sorted demands are componentwise at most the sorted stock, so some matching exists. If a matching uses a stronger sensor for the current demand than the weakest feasible one, swap their assignments (or use the unused weaker one). Repeating proves the greedy choice extends to a matching for every realized sequence. Repeated names may be answered from memory. The unspent independent bits retain their original law conditional on the hypothesis and history. Therefore every adaptive transcript is a randomized function of one fixed q-sensor product experiment. No replacement of a full joint law by independent bits is asserted for mixed-parity banks.

## The borrowed sensors have the sharp edge energy

For active i=m−2s, the oscillator bound gives Δ_i ≤ C /sqrt(m(1+s)). Set S=⌊sqrt(qm)⌋, so S≫q and S=o(m). For s<S the oscillator stays within relative O(S/m) of its fair amplitude, as in the [edge trace proof](https://github.com/eliottcassidy2000/math/blob/b466a6a6a89acd433d4b938684debf55a63ad1ad/research/euler-staircase-full-clock-linear-trace-tv.md). Thus uniformly on this region, Δ_i=(1+o(1)) |λ₂−λ₁| c_s/(2sqrt(πm)), with c_s=4^(-s) binom(2s,s), decreasing. The q-largest squared contrasts have total at least the first q edge terms, and at most their asymptotic equivalent plus O(q/(mS)) from all selected terms outside the region. This proves that the stock squared strengths sum to (1+o(1)) |λ₂−λ₁|² log q/(4π²m). The largest strength is O(m^(-1/2)), negligible relative to the stock Euclidean norm.

Relative to fair independent signs Y_i, the symmetric stock density difference is 2Σ b_iY_i plus a remainder of L² norm O(Σb_i²), by Walsh orthogonality. Hence its TV is asymptotic to sqrt(2/π) times the stock Euclidean norm by the triangular-array CLT and bounded second moments. Data processing and the full-sheet comparison give the claimed upper bound. The fixed edge bank supplies the lower bound.

The reusable mechanism is to match *named* demands before discarding the unused bits. It is an upper bound in the staircase clock experiment, not a consecutive-prime result or a proof of Gilbreath.
