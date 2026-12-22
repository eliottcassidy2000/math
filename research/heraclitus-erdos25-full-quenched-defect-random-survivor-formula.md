# Erdős #25: exact full quenched defect on the random Haar survivor

The [previous localized equality](https://github.com/eliottcassidy2000/math/blob/cdd406119cd7533e80294b0c48a038c4c2c7b82e/research/heraclitus-erdos25-exact-quenched-annealed-survivor-escape.md) removed all original Haar hits. That restriction is unnecessary for the full thinned family, provided the actual retained Haar survivor is used and the genuinely delayed multiplicity is separated. This extends [Erdős's joint annealed multiplicity law](https://github.com/eliottcassidy2000/math/blob/42df66298cfbcc5988a32449980ea621f4235629/research/erdos25-single-thinning-annealed-joint-multiplicity-rigidity.md).

## Result

Keep independent uniform marks u_q on the distinct modulus rows C_q. At probability p retain u_q<=p, with activated hit union D_p, Haar union U^p and survivor B^p. Put V(n)=number of original active hits, W(x)=number of original Haar hits, W_K the count through K. Let L be the compact set of subsequential harmonically weighted joint laws of (n,V(n)) on profinite integers times N_0 union infinity. Every nu in L has Haar first marginal and V>=W almost surely.

Almost surely on one coupled mark realization, simultaneously for every p in (0,1], the **full upper and lower logarithmic excesses** of the retained family are

    Delta^+(p) = max_(nu in L) integral_(B^p) [1-(1-p)^(V-W)] dnu,
    Delta^-(p) = inf_(nu in L) integral_(B^p) [1-(1-p)^(V-W)] dnu.

Here the excess is limsup or liminf of h_X(D_p)-mu(U^p). On the random survivor W is finite Haar-a.e.; if V=infinity the bracket is one. At p=1 the formula gives the original survivor zero-one test. The integrals are random because B^p is random, not because of a remaining tail-thinning fluctuation. At p=0 the actual excess is zero.

For a fixed nu, averaging its integrand over marks gives exactly the annealed defect

    integral_(W<infinity) (1-p)^W (1-(1-p)^(V-W)) dnu.

This is the difference of the two original multiplicity transforms. Averaging max/inf is not asserted to commute with those operations.

## Proof

Write B^p_K for the complement of the retained Haar rows through K and Z_K=union_(q>K) C_q. For each fixed p>0, conditional on x with W(x)=infinity, the chance of no retained hit is zero. Fubini at each positive rational epsilon gives mu(B^epsilon intersect {W=infinity})=0 simultaneously. By monotonicity this holds for all p>0. The sets B^p_K intersect Z_K decrease to B^p intersect {W=infinity}; thus

    eta_K(p)=mu(B^p_K intersect Z_K) -> 0

as K increases, uniformly for p>=epsilon on the same realization.

Let j=floor(log X), L_j=ceil((log(j+2))²). Ignore n<L_j at cost O(log(2L_j)/log X). Conditional on the first L_j marks, the actual tail hit read on B^p_(L_j) has mean

    h_X( 1[B^p_(L_j)] (1-(1-p)^(V-W_(L_j))) ),

where the prefix count is subtracted at n>=L_j. Changing one remaining independent row mark changes the normalized harmonic count by at most 1/q. Thus the sum of squared bounded differences is <=1/L_j. This concentration is simultaneous over p: the revealed marks partition [0,1] into at most L_j+1 intervals of constant B^p_(L_j); on each such interval use conditional mean quantile probes of mesh <=1/j, at most j+2 probes, extending to the endpoint limits with the same fixed prefix chart. Conditional tail means and actual tail counts are monotone on each interval. Almost surely no remaining mark hits a prefix boundary. McDiarmid at threshold sqrt(4 log(j+2)/L_j), union bound and Borel-Cantelli give error o(1) uniformly in p at the two endpoints floor(exp j), floor(exp(j+1)) with this same L_j. Monotone unnormalized counts in X bridge the two endpoints; the harmonic normalization changes by 1+O(1/j).

For fixed K and L_j>=K, both quantities change nonnegatively when we replace the cutoff L_j with K. Their respective increments are bounded by the same physical harmonic mass

    h_X(B^p_K intersect union_(K<q<=L_j) C_q) + o(1).

Indeed the changed survivor chart or a removed original count must hit one of those omitted cylinders. This finite set is periodic modulo a divisor of L_j!, and its normalized harmonic density differs from Haar mass by O(log(2 L_j!)/log X)=o(1), uniformly over all retained prefix patterns. Consequently

    limsup_X | h_X(D_p intersect B^p_K)
                - h_X(1[B^p_K] (1-(1-p)^(V-W_K))) | <= eta_K(p),

with early activation errors tending to zero and uniformity for p>=epsilon inherited from the same concentration and period estimates. Note why subtracting the *original* prefix multiplicity, not merely retained multiplicity, is essential: on B^p_K the discarded original hits must not be counted as delayed witnesses.

For every fixed p and mark realization, f_K(x,v)=1[B^p_K](1-(1-p)^max(v-W_K,0)) is continuous on the compact joint space, with the usual value at infinity. It is decreasing in K everywhere and on common supports V>=W. Its limit equals the claimed integrand, since W is finite almost everywhere on B^p. For every K the limsup and liminf of its empirical mean are respectively max/min over L. Decreasing continuous functionals on compact L have maximum of their limit equal to the limit of maxima (take a convergent subsequence of maximizers; test every fixed earlier functional). Infima commute directly. The errors eta_K(p) vanish. Finally h_X(D_p intersect B^p_K)=h_X(D_p)-h_X(U^p_K)+o(1), since activation differs on only finitely many n for finite K. The Haar mass of U^p_K tends to mu(U^p); hence these upper and lower limits are the full excesses. This proves the formula on the single coupled probability-one event.

## Consequences

For any fixed p strictly between zero and one, there is positive probability of positive full quenched upper excess iff some original joint limit has positive mass W<infinity and V>W. The forward implication follows pathwise from the formula; the reverse follows by averaging the fixed witness-law integral, because the Haar survival probability (1-p)^W is positive for finite W. Thus mismatch hidden inside positive finite Haar multiplicity can be exposed by actual thinning, even when e_1=0 for the original family. An almost-sure zero upper defect at one interior p for a given system is equivalent to V=W for every joint limit. This criterion does not assert that any mismatch exists. It also does not assert zero-one for the full defect when only mismatch on W>0 is present: dropping finite rows affects that survivor.

## Three historical mechanisms

- [June S10 convex-order occupancy](https://github.com/eliottcassidy2000/math/blob/cfc8b921aa5b2966ee93e1f979b8ba1c5da9c3d0/07-reflections/the-crux-is-a-convex-order-occupancy-extremality-not-a-character-sum-mac-mini-S10.md) separates the empty-sector histogram from arithmetic character shadows. Here the response is determined by the *conditional* extra occupancy V-W, not the bare count V; no claimed LRC extremality is imported.
- [June S545 clearance cascade](https://github.com/eliottcassidy2000/math/blob/27304c5c56c60077bf709f6da84aaad4755db701/07-reflections/lrc-cascade-of-conditional-clearances-cycle-exclusion-is-helly3-s545.md) telescopes actual survivor sets rather than multiplying unconditional one-runner probabilities. Here the nested random B^p_K is the correct surviving carrier and the Haar tail intersection controls the error.
- [November bounded-span ribbon transfer](https://github.com/eliottcassidy2000/math/blob/c586c91b31c78abf6579276a2dc11136c2e7c40f/05-knowledge/results/ribbon_tournaments_bounded_span_transfer_20261104.md) keeps a finite profile of the exposed prefix instead of the whole past. Here the finitely revealed marks plus prefix count form a sufficient profile for the conditional independent-tail expectation; the increasing prefix rather than a fixed automaton is crucial.

This is a pathwise reduction of the full thinned-family defect, beyond original-survivor localization. It does not prove the half-pressure identity or settle Erdős #25.
