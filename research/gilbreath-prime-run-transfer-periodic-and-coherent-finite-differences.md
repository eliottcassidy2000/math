# Two transfers to bounds on actual consecutive-prime runs

Let p_0<...<p_M be consecutive primes in [X,2X], and g_i=(p_(i+1)−p_i)/2, for X>2. Write G(X) for the largest full gap of these primes (or any uniform upper bound on gaps there). These are upper bounds on **actual** consecutive primes, not just wheel-admissible candidates.

## 1. Modular periodicity is enough; no real periodicity assumption is needed

Fix a proposed period r≤M and put H=2Σ_(i<r)g_i, the first period's displacement. Say an odd prime ℓ is coherent when g_(i+r)≡g_i mod ℓ wherever both indices occur. For each coherent odd prime ℓ≤floor(M/r)+1 smaller than X, the lane p_0,p_r,p_(2r),... is an arithmetic progression mod ℓ with displacement H and at least ℓ members. If ℓ∤H it hits zero, impossible for primes larger than ℓ. Therefore
  ∏_(coherent odd primes ℓ≤floor(M/r)+1, ℓ<X) ℓ | H,
  log H ≤ log r + log G(X).
This gives the precise certificate a tournament/transfer encoding would have to return: congruence of *named gaps* across periods at enough primes, not periodicity of an unmarked or parity-only description.

For exact periodic gaps (or when coherent primes contribute 1−o(1) of the prime logarithmic mass up to the lane length), the prime number theorem gives M/r ≤ (1+o(1)) log(r G(X)) as that bound grows, for fixed r and X→∞. To justify the cutoff ℓ<X, first use all primes through min(floor(M/r)+1,X/2); their log mass cannot approach X/2 because log(rG)=O(log X). With a fraction η of logarithmic mass missing, the same argument costs at most a factor 1/(1−η), provided the retained fraction holds through that cutoff. With E named gap defects relative to an exact periodic template, splitting at the defects gives the bound on some unchanged block of length at least (M−E)/(E+1); it does not justify treating the whole tape as one phase-coherent lane.

For the alternating g,g+1 branch this yields M≤(2+o(1))log G. The [sharp four-phase center admissibility theorem](https://github.com/eliottcassidy2000/math/blob/914f2b424cae6fa24c772771824828618a679322/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md) improves the naive factor four to **three** for its stated pattern and amplitude hypotheses: g≤G/2, while a tape requires log g≥(1/3−o(1))M (shifting between vertex and gap counts costs O(1)). With [Baker–Harman–Pintz](https://doi.org/10.1112/PLMS/83.3.532) these give (1.05+o(1))log X and (1.575+o(1))log X respectively. Using [the RH gap bound](https://arxiv.org/abs/1503.05403) instead gives (1+o(1))log X and (1.5+o(1))log X. A Cramér-type upper bound G(X)≪log²X would give (4+o(1))log log X and (6+o(1))log log X. This is an implication, not a converse or a claim of a proved Cramér bound.

## 2. Fixed-sign signed differences force span, then prime density bounds the run

Fix r≥1 and suppose the ordinary signed r-th forward differences Δ^r g_i are all ≥d>0 on the block, or all ≤−d. Set h=floor(M/(r+1)). Using Δ_h=(1+E+...+E^(h−1))Δ, where E is the one-position shift, on the h-spaced subrows gives |Δ_h^r g_0|≥d h^r. The positive and negative binomial weights each sum to 2^(r−1); as 0≤g_i≤G(X)/2, this yields
  d h^r ≤ 2^(r−1) G(X)/2.
Now sum the same h-spaced identity over i=0,...,h−1. With A_j=Σ_(i<h)g_(jh+i), the r-th signed difference of A_0,...,A_r has size at least d h^(r+1). Since all A_j are nonnegative,
  p_M−p_0 = 2Σ_i g_i ≥ 2d h^(r+1)/binom(r,floor(r/2)).
The second inequality controls the **whole span**, not just the largest individual gap.

Suppose a prime-count theorem supplies at least cY/log X primes in every interval of length Y≥T(X) inside [X,2X]. If the block span reaches T(X), consecutiveness gives M+1≥c(p_M−p_0)/log X. Hence, allowing bounded small M,
  M ≪_r 1 + min( (G(X)/d)^(1/r), max( (T(X)/d)^(1/(r+1)), (log X/d)^(1/r) ) ).
Use for example the [7/12 short-interval prime number theorem from Huxley's zero-density bound](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173), with T(X)=X^(7/12+ε), to obtain M≪_ε X^(7/24+ε) for strictly monotone prime half-gaps (r=1,d≥1). More generally this yields exponent min(0.525/r,(7/12)/(r+1)) up to ε for fixed r. Under RH the usual prime-count estimate gives a threshold T(X) of order sqrt(X) log²X with a sufficiently large constant; under a Cramér-type gap bound the first test alone makes a fixed-sign depth-r run at most O_r(1+(log²X/d)^(1/r)).

## What this would take to prove Gilbreath

On a cone where each of the first r absolute-difference steps has one consistent comparison sign across its row, the output at depth r equals one global sign times the ordinary Δ^r applied to the half-gaps. Thus a *nonzero* run with such an orientation witness falls under §2. Without those sign marks, absolute differences cannot be replaced by signed forward differences. The [alternating admissible family](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) already gives arbitrary wheel lengths for unit absolute differences while the signed first differences alternate. Conversely the signed inequalities say nothing about a long zero run. Nor does a right-tail run bound alone certify the left wall of the prime triangle.

The split is therefore usable: a modular period witness turns a gap theorem into a logarithmic length bound; a coherent orientation witness turns prime density into a signed-run bound. Neither witness follows from the existing abstract tournament quotient, and neither implication on its own proves Gilbreath or RH.
