# Andrica via a sharp local second-moment remainder threshold

The second-moment route need not improve the leading logarithmic variance term. Let θ(t)=Σ_{p≤t}log p, J(Y,h)=∫_1^Y(θ(t+h)−θ(t)−h)^2 dt. Write

J(Y,h)=hY(log(Y/h)−c)+E(Y,h)

for any fixed real c. The relevant conjectural asymptotic and already-known qualitative localization route for consecutive squares are in Bazzanella, [Primes between consecutive squares](https://iris.polito.it/retrieve/handle/11583/1397858/44330#page=3), Conjectures 2–3; this note quantifies the threshold directly for Andrica.

**Local threshold.** If for all sufficiently large real X, setting h=√X,

E(X+h,h)−E(X,h) ≤ (1−ε) Xh,

with fixed ε>0, then Andrica holds for all sufficiently large primes. It is sufficient to check this inequality only at prime starting positions X.

Indeed if p is a counterexample, next prime q satisfies q−p≥2√p+1. Set h=√p. For t∈[p,p+h], θ(t+h)−θ(t)=0. Hence J(p+h,h)−J(p,h)=h³. By differentiating the main term with respect to Y, its increment is at most h²(log((p+h)/h)+1+|c|). Dividing by ph=h³, the contribution is at most [log(√p+1)+1+|c|]/√p, which tends to zero. Any p with that explicit expression < ε is excluded. In particular a uniform global second-order remainder |E(Y,h)|≤aYh for any a<1/2 at these two endpoints suffices eventually: the normalized difference is ≤a(2+1/√p). A mere first-order asymptotic with relative o(1) in hY log(Y/h) does not supply this condition.

**Discrete ternary alternative.** Group starting positions into square rungs [n²,(n+1)²), use h=n and a grid with spacing n/3. A failing Andrica gap at p in this rung has g≥2n+1; the empty-window starting interval [p,q−n) has length ≥n+1. It contains at least two complete consecutive grid cells of width n/3. Their combined local increment is exactly (2/3)n³. Thus it suffices to certify every consecutive two-cell pair meeting the rung or its next n-length extension has J increment strictly below (2/3)n³. Each certificate can instead bound a local E increment with constant <2/3 times n³, because the leading logarithmic main increment is O(n² log n). No search over arbitrary positions or h is needed. A three-phase parent has children of equal width, and the two-child register is the required overlap; a single global average loses its location. The threshold is exact for an entirely empty pair of cells, not an assertion of prime randomness.

**What RH alone gives.** The established Selberg-type bound ∫_X^{2X}(θ(t+h)−θ(t)−h)^2 dt ≪ Xh log² X yields only O(log² X) possible failing gaps starting in [X,2X], by taking h=√X, using disjoint empty starting intervals of length h and integrating through 3X. See Ramachandra et al. [mean-square bound](https://www.impan.pl/shop/publication/transaction/download/product/109001?download.pdf=#page=4) or the explicit large-gap bound in [The sequence of prime gaps is graphic](https://link.springer.com/article/10.1007/s00208-023-02574-1). A sharpened leading variance of size Xh log X still leaves O(log X) candidates. The secondary remainder or local increment is the actual missing input. These conditional tail statements do not prove the required hypothesis, and a full Andrica proof needs an effective cutoff and finite verification below it.

**Roots:** prime-gap Gilbreath overlapping first-hit windows, square/pronic lattice seam, ternary parent/three-child decomposition with named rather than aggregate defect. The peer fourth-moment strategy pays for a single void with a larger power of h; this approach spends the second moment's *local* remainder instead, retaining the log in its main term.

## Effective full conditional version
Take c=γ+log(2π) (in particular |c|<3). Suppose |E(Y,h)|≤0.49Yh for the two endpoints Y=X and X+√X, h=√X, all X≥2^64. The normalized contribution from E is at most 0.98+0.49/√X, and the main term contributes at most (log(√X+1)+4)/√X. Their sum is strictly below one at X=2^64 and decreases thereafter. This would prove all Andrica by the published record-gap verification of [Visser (2019), v3](https://arxiv.org/abs/1812.02762), which covers every prime below 2^64 (including the six exceptions to his stronger half-unit conjecture, none of which fails ordinary Andrica). This is an explicit sufficient secondary-error assumption, not an established bound.
