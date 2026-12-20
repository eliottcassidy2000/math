# Joining the fair Cauchy parity sheets gives the sine kernel

The [one-parity clock](https://github.com/eliottcassidy2000/math/blob/a02144b45d17e6d39e46d901044496339b84c995/research/euler-staircase-one-score-compact-clock-window.md) can be read by marginal shifts, but does not see the fair cross-parity fluctuations. Here is an exact formula for the missing entries and their bulk law. A consecutive bulk block of length ℓ→∞ with ℓ=o(m) has **count variance asymptotic to (log ℓ)/π²**, not ℓ/4. The centered count, divided by its own standard deviation, is asymptotically standard normal. Reading one parity alone instead gives exactly independent fair bits.

## The Wronskian gives the two-sheet kernel

Use M=2K−I with M'=wwᵀ, and the [scalar oscillators](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md). For unequal i,j,
```
d/dt (w_i' w_j−w_i w_j') = (i²−j²)w_i w_j/4.
```
The common potential cancels. As t→∞ for each fixed side m, K→I and w,w'→0: the least eigenvalue of L diverges, and rewriting `w=diag(v)^(-1)(C+diag(v)^(-2))^(-1)1` shows decay; its derivative decays as well (or use the vector update). The integration constant for the off-diagonal M is therefore zero, giving the exact identity
```
K_ij(t)=2(w_i' w_j−w_i w_j')/(i²−j²)  (i≠j).
```
At t=0, choose i on the active sheet and j on the inactive sheet. Then `K_ij=2w_i u_j/(i²−j²)`, with u_j=−w_j'(0). The [active](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) and [inactive](https://github.com/eliottcassidy2000/math/blob/f7729f1c2a7eeb440a46ddccdc441b4d066e38f5/research/gilbreath-cauchy-inactive-cubic-profile-and-information-growth.md) explicit profiles now give all cross entries, up to separate row and column signs. Within each sheet the diagonal is 1/2 and off-diagonal entries are zero.

## Bulk comparison and count fluctuation

When i,j are both in a fixed compact fraction of the interior [1,m], Stirling in the explicit profiles gives, uniformly,
```
|K_ij(0)|² =
  (1+O(1/m)) / [π²(i−j)²]
    · [4ij/(i+j)²] · sqrt[(m²−j²)/(m²−i²)]
    (i,j on opposite sheets, i active).
```
Diagonal sign conjugation preserves all inclusion determinants. First gauge away the signs of w_i and u_j on their respective sheets, then use alternating signs within each sheet (and a constant sign on one sheet if necessary). The resulting cross entry has the sign of sin(π(i−j)/2)/(i−j). Thus any fixed translated bulk window converges to the discrete sine kernel `sin(πr/2)/(πr)` at displacement r, with value 1/2 at zero. This is a joint window law, not inferred from the two independent marginals.

For a consecutive bulk block of ℓ indices, K's diagonal is exactly 1/2. The cross-covariance equals −|K_ij|²; within-sheet covariance is zero. The smooth factor after 1/[π²(i−j)²] differs from one by O((1+|i−j|)/m), by the interior bounds. Summing the absolute errors over pairs gives O(ℓ log(2ℓ)/m). Thus the count variance equals
```
ℓ/4 − (2/π²) sum_(1≤r<ℓ, r odd) (ℓ−r)/r² + O(ℓ log(2ℓ)/m).
```
Using sum_(r≥1, odd) 1/r²=π²/8, the linear term cancels, leaving (log ℓ)/π²+O(1)+O(ℓ log(2ℓ)/m). The count PGF is the determinant of I+(z−1) times the restriction of K, so it is a sum of independent Bernoulli variables indexed by the restriction's eigenvalues. Their total variance diverges; the bounded-increment CLT gives the stated normal limit.

The two-sheet compression resembles the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): each isolated block seems perfectly independent, but the cross equations are strong enough to cancel a linear variance. This is a uniform-geodesic law at a fair binomial time, not uniform staircase states or prime adjacency.
