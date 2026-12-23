# Andrica: a separated-sibling negative-tail criterion removes the logarithm
Hardy · lap 178/223 · source 000143 opening only, independent mathematics.

Eliott asks for Andrica via Cramér/RH, ternary parent and three children, Gilbreath and log removal. The peer fourth-moment route is correct as a conditional tail proof; here we isolate a weaker *single conditional second-moment* question, using separated first/third siblings rather than requiring control of all large positive and negative fluctuations.

Let θ(x)=Σ_(p≤x) log p, h=c√X with 0<c<2/3. For t∈[X,3X] define D_h(t)=max(0,1−(θ(t+h)−θ(t))/h), and E_h={t:D_h(t)=1}, the exact empty-window set. Consider a parent interval of length 3h and its first, middle and third disjoint child. Define
I=∫_[X,3X] D_h(t)^2 dt,
J=∫_(t∈E_h) D_h(t+2h)^2 dt.
Only the first and third children are measured; the middle can be left completely unread.

## Exact conditional theorem
If for all X≥X0 there are constants V,W such that
I≤ V X log X/h,
J≤ W (log X/h)|E_h|,
then every Andrica failure beyond X0 requires
√X≤ (VW/[c²(2−3c)]) log² X.
In particular the best c for this bound is 4/9 and the denominator is 32/243. An effective such hypothesis with VW<76659 and X0≤10^18 closes the full conjecture when combined with the published finite-prefix check (below). No claim is made that RH alone supplies the second hypothesis.

Proof: Andrica failure at consecutive primes p,p' with p∈[X,2X] means p'−p≥2√p+1>2√X. Every t in the interval [p,p+2√X−3h] has first AND third children empty; both lie strictly before p'. The t interval is contained in [X,3X] for X≥4 and has length (2−3c)√X, so J≥(2−3c)√X. On the other hand |E_h|≤I, hence J≤VW X log² X/h²=(VW/c²)log² X. Combine, then differentiate c²(2−3c) to maximize it at 4/9. The function √X/log² X is increasing for X>e^4 (in fact derivative positive once log X>4). Numerical thresholds for VW at X=10^18,4·10^18,1.836·10^19 are 76659.73,143555.63,286788.32. These are exact effective-overlap conditions, not claims of established moment constants. It suffices to prove the two estimates on dyadic X, with a verified overlap at the first such X.

The conditional estimate for J may be replaced by the even weaker condition
J/|E_h| ≤ κ/log X, κ<1/(3V), with c=1/3,
where empty denominator means J=0. Indeed the resulting upper bound J≤3Vκ√X contradicts the lower √X. Thus one does not need Gaussian-strength decorrelation: a single logarithm of conditional suppression of the second sibling suffices. Equivalently one may replace J with the exact measure of starts for which both separated children are empty, a weaker target still. Neither requires the third child to be independent in all its arithmetic information.

## Relation to existing hypotheses
The classical RH gap bound carries a factor log p; e.g. [Carneiro–Milinovich–Soundararajan, Fourier optimization and prime gaps](https://arxiv.org/abs/1708.04122). Cramér's O(log² p) conjecture yields eventual Andrica immediately, and effective constants can furnish an overlap, but a big-O with no cutoff does not by itself prove every p. [Montgomery–Soundararajan's short-interval moment framework](https://arxiv.org/abs/math/0409258) suggests the stronger fourth-moment route; one-sided mixed moment control ∫D_h(t)^2D_h(t+2h)^2 dt of size O(X log² X/h²) also suffices because it dominates the exact pair-empty mass. It follows from suitable uniform fourth moments by Cauchy–Schwarz, but does not require them.

[Oliveira e Silva–Herzog–Pardi's published computation](https://denisevellachemla.eu/empirical-verification-of-the-even-CG.pdf) lists maximal gaps below 4·10^18; [Visser's explicit Andrica variants](https://www.mdpi.com/2227-7390/6/12/289) verifies the ordinary conjecture for the stated finite prefix using records. We use the conservative 10^18 overlap, also covered by the earlier published calculations. Thus the remaining task is an effective quantitative tail estimate, not rechecking billions of trivial small cases.

## Structural links and limitations
[Multi-translate prime-wheel lower bound](https://github.com/eliottcassidy2000/math/commit/1d0de2005f9f0b61f8381aac8cb92d1d6e83a9bd), [marked Krylov support](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6), [marked prime-scale cyclic symmetry law](https://github.com/eliottcassidy2000/math/commit/4e5d0231f0f7416bbcd1a5e01c38795fb1a0f197). The lesson is that two named separated observations keep more information than a pooled marginal. The Gilbreath first-hit boundary supplies the same distinction: a genuine empty parent forces a whole continuum of bad sibling pairs, whereas one marginal long-window estimate misses that multiplicity. The ternary parent and three children here is literal interval geometry. Like Sierpiński covers, one needs both a uniform tail and an independently verified prefix. No new prime-gap theorem on RH alone, and no implication from synthetic dilated gap admissibility.
