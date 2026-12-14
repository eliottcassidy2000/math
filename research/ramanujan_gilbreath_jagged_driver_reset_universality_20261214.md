# The fold reset clock is universal for jagged dense banks with sparse holes

Let fresh independent drivers on {0,...,C} have probabilities p_e with p_e≤B/(C+1) for all e and p_e≥a/(C+1) except at o(C) indices, for fixed a,B>0. Let μ_C be their mean. From any initial step-two interval inside the cap with its number of adjacent pairs tending to infinity, the reset time T_C satisfies

    T_C / (2 μ_C) → W in distribution,

where W is the [growing-width uniform-driver law](https://github.com/eliottcassidy2000/math/commit/3838ea34c8100dce16b55ad9d897e116a48f9ebf). No limiting mean μ_C/C, Lipschitz driver density, or convergence of the point probabilities is required. Entire driver slots can be removed on the exceptional set. This strengthens the [smooth-density result](https://github.com/eliottcassidy2000/math/commit/d3e673778f1084952066cf2ec8b4be0aaf10941b); it does not apply to sparse alphabets or actual prime gaps.

## Shift the stationary weight, not the rough law

Use the unrestricted midpoint transition X↦|X−E|. With q_x=P(E≥x), its exact stationary weights are w_0=q_1 and w_x=q_x+q_(x+1) for x≥1, normalized by 2μ_C. The same telescope gives sum_x π_x p_x=q_1/(2μ_C), as in the smooth calculation. The lower bound off o(C) sites implies μ_C is bounded below by a positive constant times C, so π_x=O(1/C). Extending π by zero to all integers, its discrete total variation sum_x |π_(x+1)−π_x| is O(1/C): it is decreasing from x=1 onward, with only the initial boundary steps. Thus

    |sum_x π_x p_(x+d) − q_1/(2μ_C)| = O(|d|/C²).

Indeed reindex the sum and bound the translated stationary-weight difference in l¹ by |d| times its discrete variation, then use the upper point-probability bound. No difference p_(x+1)−p_x is ever estimated.

## A dense remainder still gives uniform contraction

For any initial x and target y≤floor(C/2), choose e=x−y if x≥y, or e=x+y otherwise. This valid driver produces y, and for fixed x the choices are injective in y. Each of two starting centers loses at most o(C) targets to missing or underweight drivers. The two transition rows thus overlap on at least floor(C/2)+1−o(C) targets with both weights at least a/(C+1). The standard total variation overlap coupling gives geometric contraction, uniformly in C. Compare the [older Syracuse finite-section audit](https://github.com/eliottcassidy2000/math/blob/cac59265c57e388aaf6fc103eda0b63944af369a/05-knowledge/results/syracuse_transfer_finite_section_20261027.md), where a spectral gap alone did not price the transient; here we use row overlap directly. This is a different Markov carrier, not a Syracuse law.

## Finite radii and the boundary between regimes

At any fixed radius k the strict radius jumps to j<k are supplied by the same finite sets of relative positions as in the [uniform and smooth derivations](https://github.com/eliottcassidy2000/math/commit/d3e673778f1084952066cf2ec8b4be0aaf10941b). Let r_(k,j) be their cardinalities. At a virtual center outside [k,C−k] declare no hazard. This removes O(k/C) stationary mass, hence O_k(C⁻²) hazard. The stationary jump intensity is consequently r_(k,j)/(2μ_C)+O_k(C⁻²), since p_0=O(1/C). Before first shrink the physical center follows the virtual unrestricted transition exactly. Sum these hazards inside blocks of floor(sqrt(C)) draws. The geometric mixing transient contributes O_k(1/C), and double virtual hits contribute O_k(1/C) by the uniform O_k(1/C) per-draw hazard. Iterating blocks gives an exponential holding time in units 2μ_C with rate sum_j r_(k,j), and jump type proportional to r_(k,j), uniformly over initial legal centers. Inducting on k gives the uniform-driver clock V_k from every fixed radius k.

For the passage from large radius, a strong jump uses relative positions |d|≤k/2 and gives new radius at most 3k/4. If k≥εC for any fixed ε>0, all but o(C) of those drivers have weight at least a/(C+1), so a strong jump has conditional probability ≳k/C in one draw. For 4≤k≤εC, retain the same strong virtual hazard g_k, setting it to zero outside [k,C−k]. For each of its O(k) relative positions the weight shift error and removal of the illegal band together cost O(k/C²), so its stationary mean is ≳k/C for sufficiently small fixed ε. Everywhere g_k≤O(k/C). After a sufficiently large *fixed* number L of virtual mixing steps, its mean is still ≳k/C, uniformly in the start. The chance of a virtual hit at the final draw and any earlier virtual strict shrink is O_L((k/C)²): all conditional hazards are O(k/C) at this fixed k. Take ε smaller if needed. On the remaining event the real center agrees with the virtual one up to the final strong fold. Thus a block of L+1 draws has a strong shrink with probability ≳k/C. These constants can be chosen before taking C large, independently of the hole locations.

Three strong shrinks leave any dyadic radius band. Partition into such bands above K; the conditional expected residence is O(C/K) in total. This also holds for the two regimes together by using fixed-length trial blocks and treating earlier exit from the band as success. When first crossing below K the radius is at least floor(K/2) by the two-to-one property, so the residual finite-width law is a mixture of V_k with floor(K/2)≤k<K. Sending C then K to infinity finishes the claim by the uniform-driver entrance law. In particular no averaging in the parameter C or in cap-sized driver windows is hidden in the proof.

Executable checks use 528 irregular integer weight laws including missing slots, 4,752 stationary hazard shifts, and 249,480 transition row overlaps. The limit is proved by the argument above, not inferred from these finite checks.
