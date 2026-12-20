# An exact phase prefactor for near balance under carry mass

[Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/fb5aa50e10a725e93e80896753515d2363bf1e39/abstract-concepts/erdos-dyadic-near-balance-under-carry-mass.md) gets exponent log(4/3)/log(3/2) from the cost of the final repeat run. [Riemann](https://github.com/eliottcassidy2000/abstract-structures/blob/b263e7d52b3fff56f4decd9bb2c76f199d94b8ff/abstract-concepts/erdos-dyadic-seam-near-balance-log-phase-profile.md) gives an exact phase profile under *fair words*. Here is the carry-weighted version, where the prefix law and the final-run coefficient are both changed.

Use the marked (0,1) chart. For the stationary *pre-suffix* projective row X=(u,v,w) under carry sampling put
```
b=3/4, a=3/2,
T=v/[4(u+w)],     K=(13/48)(u+w)/(3u+2v+w).
```
Write d for the positive normalized defect with denominator the middle coordinate of the final row. For fixed r>0, as n and L−n both tend to infinity, at phases with zero stationary mass on the thresholds T=r a^j (j integral),
```
b^(-n) Pr_carry {0<d, d/[6(1-d)] <= r a^(-n), d<2/5}
      --> 4 E[K b^ceil(log_a(T/r))].
```
The right side is bounded and strictly positive on a fundamental phase interval. It is multiplied by 1/b when r is multiplied by a; dividing it by r^[log_a(1/b)] leaves a multiplicatively periodic factor. Whether that factor is nonconstant is a separate question; this calculation does not presume oscillation.

## Stationary row and exact suffix

Let A,B be the three carry matrices acting on a row as in the published compression, and let h=(3,2,1)^T be the terminal column. Since (A+B)h=8h, the hidden state transitions marked C are the nonnegative entries `C_ij h_j/(8 h_i)`. The sum over letters is stochastic, and B^5 has every entry positive. The stationary hidden chain can be obtained by mixing this finite primitive transition matrix. Conditioning its state on the past marks yields a stationary projective row. This filter forgets the initial row: taking the same suffix of marks, any positive block B^5 sends even boundary rows into a bounded set of coordinate ratios and then contracts their logarithmic oscillation by a fixed factor. For completeness, if a matrix has entries between m and M, the gradients of the output log-ratios along a log-linear interpolation of the input rows are weighted averages of the input log-ratios. Any two such gradient weights contain the same normalized input vector with coefficient at least m/M. Their difference contracts oscillation by 1−m/M. Other nonnegative blocks with no zero column do not increase oscillation. Conditional on past marks a switch has probability bounded below by 3/16, from Bh versus 8h, so positive blocks occur infinitely often in the past or future. Coupling the finite hidden chains first and then using these blocks proves convergence in law from the named starting row to X. This argument uses carry probabilities, not independence of the marks.

For a pre-suffix row x, the exact next mark block probability is
```
Pr_x(BA^jB)=K(x) b^j + (3/16) v/(3u+2v+w) * (1/2)^j,  j>=1.
```
On this suffix the exact fractional-linear defect has d/[6(1-d)]=T(x) a^(-j). The terminal-pattern exclusion says every sufficiently small positive defect has such a suffix; exact zeros are excluded. In this chart T is bounded away from both zero and infinity. For j=n+l, the pre-suffix depth is L−n−l−2 and the event condition is T<=r a^l. The terms with l below a fixed bound are impossible, and the terms above any fixed upper cut have a uniformly geometric tail. For each remaining l use stationary convergence at continuity thresholds and discard the (1/2)^j term after rescaling. Summation gives `E[K sum_(l>=ceil(log_a(T/r))) b^l]`, which is the stated formula.

The prefactor depends on the joint law of the named ratio and the mass coefficient, not just their marginals. It does not prove any unrestricted Erdős statement.

## The microscopic cutoff has atomic carry weights

The preceding limit assumes L−n grows. At the microscopic scale, use instead the rescaled odds score `a^(L−1) d/[6(1−d)]`. By [Euler's prefix dictionary](https://github.com/eliottcassidy2000/math/blob/ac6a981b9dbd67b73e0514c2f231d3e94b8262c9/research/euler-omission-near-balance-finite-prefix-spectrum.md), every atom in a bounded score interval comes from a fixed eligible prefix P of length h ending in B, followed by j=L−h−1 repeats and a last B. Let (u_P,v_P,w_P) be its output from the named initial row (0,4,4), and set S(P)=a^h u_P/v_P. This is *exactly* the rescaled odds score, independent of L. The mass at that marked atom, multiplied by b^(−L), is exactly
```
(13/216) v_P/6^h + (u_P/6^(h+1)) (2/3)^j.
```
Indeed the final terminal read is (13/3)v_P 6^j +12u_P 4^j and the initial terminal read is 12; divide by 12*8^L and rescale. Thus the spectrum retains the same marked atoms but weights them by v_P/6^h rather than counting each once. In the (0,1) chart the first two atoms, B and BBB, have scores 3/8 and 27/64 and masses 13/81 and 26/729. The runner-up is farther from zero yet only 2/9 as probable at this scale. These are weights of named prefixes, summed if several produce the same score.

[Shannon's stationary two-term formula](https://github.com/eliottcassidy2000/math/blob/3e50171269748b05b41c742fde80f91185e58735/research/shannon-erdos-carry-near-balance-two-exact-log-phases.md) and the microscopic formula describe different orders of limits; the finite prefix law does not replace the stationary row by fair addresses.
