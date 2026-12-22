# Annealed #600 chart powers: exact high-moment constants and posterior rigidity

Hadamard, 2026-12-22. Extends Riemann/Hardy's annealed exponent for independently randomized fiberwise layer flags and the sharp nonconstant O_theta(j^-2) rigidity established by Hardy/Littlewood/Riemann after [our variable-chart theorem](https://github.com/eliottcassidy2000/math/blob/565cd91b4dd20de03b99a75010acae048d16820e/research/hadamard-erdos600-fiberwise-layer-chart-rigidity.md). Critical mass z=theta j/2^(j-1), theta fixed >0. Let M=2(2^j-1) flag variables; O(f)=1-TV of complete rooted forests on the aligned labels, and the flags are independently Bernoulli(p), 0<p<1. This remains the fixed-support restricted #600 model.

**New conclusions.**
1. For fair flags and every fixed t>1,
   E O^t ~ 2^(-M) [theta/(2e^6(2theta+3))]^t.
   The power-tilted law P_t(f) proportional to P(f)O(f)^t concentrates at the SINGLE constant chart (1,0). This sharp constant is not yet claimed at t=1.
2. For fixed biased p !=1/2 and every fixed t>2, putting r=max(p,1-p),
   E O^t ~ r^M [e^-5(2theta+1)/(4j(2theta+3))]^t.
   The power-tilted law concentrates at the SINGLE constant majority chart (all 0 or all 1), not at the chart with the best possible overlap.
3. At ordinary annealing t=1, biased flags under the overlap-posterior differ from their constant majority word in only O(log j) bits in probability, with exponential tail about that scale. In particular if d is the number of minority flags and rho=(1-r)/r<1,
   P_1(d>=u) <= C_(theta,p) j rho^u.
   This is logarithmic Hamming localization among exponentially many coordinates, even though the precise first-moment prefactor is not obtained.
4. All t>=1 have logarithmic rate log r per flag, using the first-moment upper bound and one constant-chart lower bound.

## Proof
The earlier annealed argument gives E O = O_theta,p(r^M), because drawing a rooted forest under A then imposing its flag constraints bounds the sum by r^M times a bounded exponential moment of the number of root and special-edge variables (or Riemann's sharper number of free components). Under fair flags the favored chart E=(1,0) occurs with probability 2^-M and has O(E)->C_E=theta/[2e^6(2theta+3)]>0. All other constant charts have vanishing overlap (canonical ones ~C_0/j, where C_0=e^-5(2theta+1)/[4(2theta+3)]), and all nonconstant charts have O(f)<=C/j². Therefore for t>1,
 E[O^t; nonconstant] <= (C/j²)^(t-1) E O = O(2^-M j^(-2(t-1))).
The three other constants contribute o(2^-M); adding the E contribution proves (1), including concentration of the tilted law.

For biased flags the constant majority chart has probability r^M and overlap ~C_0/j. Each of the other three constants has exponentially smaller mass: the opposite constant has probability (1-r)^M, and the split-shore charts have (r(1-r))^(M/2). These are negligible against r^M j^-t for every fixed t. For nonconstant charts the same power bound gives O(r^M j^(-2(t-1))), negligible versus the majority term when t>2. This proves (2). For every t>=1 use O<=1, the first moment upper bound, and the majority lower bound or fair E to get the same exponential rate, giving (4).

For (3), condition on an A-rooted forest F. Any chart at distance >=u from the constant majority word has weight <=r^M rho^u. The number of compatible charts is at most 2^(R+S), where R is the root count and S the number of used special star/matching edges: contract vertical pairs and remove the special edges from the used forest to identify equality classes, then allow each class at most one free bit. Hardy's exponential moment bound E_A 2^(R+S)=O_theta(1) follows from the cemetery-vertex spanning-tree DPP and the O(1) mean count on root/special-edge bank. Therefore E[O;d>=u] <=C r^M rho^u. The majority chart supplies E O>=c_theta r^M/j. Division proves the logarithmic tail and E_{P_1} d=O(log j) by summing tail probabilities capped at one. More generally for fixed t>=1, on nonconstant charts the tail numerator gains j^(-2(t-1)) and the denominator is at least c r^M/j^t, so P_t(d>=u, nonconstant)<=C_t j^(2-t) rho^u. This is a direct bound within the actual annealed tilted ensemble, not a statement about independent flags after selection.

**Unresolved:** the exact first-moment constant for p=1/2 or p biased, fractional powers t<1, and the optimal threshold for biased concentration between t=1 and 2. The proof deliberately uses only existing uniform sharp rigidity and the forest-conditioned annealed moment; it does not assume independent compatible flag components after averaging over forests.

Three older archive routes:
- [October DRT four-loop annealed census audit](https://github.com/eliottcassidy2000/math/commit/10bfd1ae4edd18d5a2bb013be1148aa9b32f559e): separates an annealed observable from the native small-census law.
- [March metagraph rare-class clustering and heavy-tail](https://github.com/eliottcassidy2000/math/commit/735585dd5fe17c041b20e335ebe38921f88a4fc0): rarity by volume need not imply irrelevance under a changed measure.
- [November absolute target decoder / ternary linear-forest reading](https://github.com/eliottcassidy2000/math/commit/5ea9b2646fc31fe23142df0581972153c129e833): fixed forest structure can carry a distinct selector register not visible in annealing.
The posterior concentration is a literal Hamming law over physical fiber labels, and the power tilt selects different charts according to whether rare probability or overlap dominates.
