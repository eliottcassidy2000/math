# Exact correlated half-gap matcher variance and seam

The [fair finite-strip telescope](https://github.com/eliottcassidy2000/abstract-structures/blob/5043ae7ff008a1315b630560b0908991e08ed687/research/gilbreath-fair-matcher-finite-strip-resolution.md) and [two-state deletion comparison](https://github.com/eliottcassidy2000/math/blob/33ad6dbce512447388c04e0b0824fcb5b17daa0b/research/gilbreath-growing-wheel-saturation-exact-coefficient.md) extend to correlated sign tapes. Fair one-site marginals do not determine the gain.

For signs Z_i∈{−1,+1}, let Y_0=0 and Y_{i+1}=clip(Y_i+Z_{i+1},−h,h), where h is a positive integer. Write O_{i+1} for attempted overflow, and for |ρ|<1 set a=ρ/(1−ρ), v=1+2a, W_i=Y_i+aZ_i, and ξ_{i+1}=(Z_{i+1}−ρZ_i)/(1−ρ). Then, pathwise,
```
(2h+v) Σ O = Σ ξ² + 2Σ W_i ξ_{i+1} − (W_N²−W_0²).
```
The free update is W_i+ξ_{i+1}. At overflow the unclipped and clipped corrected values are (h+a+1)Z_{i+1} and (h+a)Z_{i+1}: the squared loss is exactly 2h+v. Squaring the free update and telescoping proves the identity.

For a symmetric Markov tape with E[Z_{i+1}|Z_i]=ρZ_i, the innovations have conditional mean zero and second moment v=(1+ρ)/(1−ρ). Thus EΣO=(Nv−E W_N²+E W_0²)/(2h+v). The switch optimizer max_σ(Σσ_iZ_i−2h·#switches) keeps two terminal scores and allows a paid switch after each update. The half-difference is Y_i; at overflow the lower score rises by two, increasing their mean by one. The final maximum equals ΣO+|Y_N|. The exact limiting reward per sign at price K=2h is v/(K+v), with finite expected total equal to Nv/(K+v)+O_ρ(h+1). Adjacent even prices bound every real price by monotonicity. Apply the two deterministic deletion comparisons at prices 2/λ+2 and 2/λ−4 from the linked note: the optimizer on N signs has expectation
```
N(1−λ/2+vλ²/4+O_ρ(λ³))+O_ρ(1).
```
Here Z is the gap-match sign relative to a fixed alternating phase, not the raw residue. Every sign tape is realizable by a residue tape using consecutive XOR and an initial residue. Persistence ρ=1/2 triples the fair gain, while ρ=−1/2 divides it by three; these are correlated benchmarks, not an assertion about actual primes.

The deterministic test when h→∞ and h²=o(N): it suffices to have ΣZ_iZ_{i+1}=ρN+o(N) **and** ΣW_i(Z_{i+1}−ρZ_i)=o(N) at the relevant walls. The first controls Σξ², not the interaction. The periodic balanced (+,+,−,−) tape has zero asymptotic lag-one correlation but no overflow for h≥2 from zero; the interaction cancels the entire bare variance over complete periods.

Related archive mechanisms: [actual cap-six prime runs](https://github.com/eliottcassidy2000/math/blob/d31093b55768b9f602cb07840c882b2267a4bb1e/research/gilbreath-full-gap-four-six-exact-prime-run-maxima.md) separate real gap-twos from parity aliases; [Klein/torus rectangle gluing](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) isolates one mixed comparison missing from a coarse read; [graphic genus charging](https://github.com/eliottcassidy2000/math/blob/5eea923b9517573bbc310ca899865eb0d892f0c3/research/parity-holder-surface-cycle-codes-log-genus-gap.md) is a different boundary-accounting argument in which replacing a raw observable by a conserved one matters.

## Decomposing the actual prime-strip excess

[Weil independently obtained the Markov coefficient from stationary mass](https://github.com/eliottcassidy2000/math/blob/c13c7515b374f21723cba796af00bd6ad39719e8/research/weil-gilbreath-weak-penalty-markov-correlation-and-prime-audit.md) and computed the actual four-state matcher on odd primes through 5,000,000. The pathwise formula locates the missing term on the same 348,511 gap signs. Fit ρ from the adjacent product mean (0.02365498838). Initialize at the first gap sign and Y=0; there are 348,510 updates. The columns below are wall, overflow count, signed interaction per update, and endpoint correction per update:

```
  5   34352    +0.040570     0
 10   18206    +0.051117    +0.000011
 20    8898    −0.000321    +0.000104
 50    3188    −0.124114     0
100    1290    −0.297115    +0.007166
200     746    −0.125456    +0.064540
```

Replay by sieving odd primes, taking Z_i=(−1)^((p_{i+1}−p_i)/2+i) with i starting at 0, and accumulating the displayed identity. The fitted ξ² average is v≈1.048456 by construction. At wall 100 the interaction accounts for far more of the discrepancy than the finite endpoint correction. These are exact overflow counts and rounded decompositions for the ideal switch on actual prime input, not empirical limits or the four-state matcher optimum.
