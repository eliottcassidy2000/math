# Tree entropy random-past identity at the natural finite-log-degree hypothesis

2026-12-22. Addendum to [the massive determinant interpolation for Mészáros Question 7.4](https://github.com/eliottcassidy2000/math/blob/c430e59241b227b14a7a3f4f1174f15dbfd66a34/research/nemenyi-meszaros-question74-unimodular-tree-entropy-random-past-massive-interpolation.md). This replaces the finite expected degree assumption by the natural hypothesis E log deg(o)<infinity from [Lyons's Theorem 3.1](https://arxiv.org/pdf/0712.3035#page=6), including graphs with infinite mean degree. No finite graph approximability is assumed. We still request independent scrutiny of both notes, and do not claim the case E log deg(o)=infinity where the classical expression requires separate extended-real analysis.

**Theorem (candidate, extending the first proof).** For any connected infinite unweighted locally finite unimodular random rooted graph with E log deg(o)<infinity,

    tau log L = (1/2) E sum_(e incident o) h_random-past(WUSF,e).

Two refinements suffice: use the actual edge-and-ground incidence projection rather than the doubled complement dilation, and bound the entropy on unbounded edge carriers by the named outgoing parent probabilities. Both are needed; normalizing by expected degree is unavailable in this setting.

## 1. A unit trace projection on a possibly infinite-trace carrier

For each z>0 introduce the Hilbert space of all ordinary edges together with one ground site at each vertex. This is the literal massive forest carrier, not an arbitrary second copy of the possibly infinite edge space. The map

    J_z = [ B* ; sqrt(z) I ] (L+zI)^(-1/2)

is an isometry from the vertex Hilbert space to that carrier (use the closed incidence form definition if L is unbounded). Its range projection Pi_z=J_z J_z* has ordinary edge block K_z=B*(L+zI)^(-1)B and ground block z(L+zI)^(-1). It is the projection DPP of the massive rooted forest including its grounds. Adding ground labels is not a reveal action; we condition only on the ordinary edges.

Assign each edge site to one of its endpoints by an independent fair orientation mark, and each ground site to its own vertex. For a positive operator on this carrier define the root trace as the expected sum of diagonal entries of sites owned by the root. Mass transport of squared entries of J_z gives

    tau_carrier(Pi_z)=tau_vertex(J_z*J_z)=1,

even when tau_carrier(I)=infinity. Equivalently edge diagonals are counted by half the incident-edge sum in expectation. The analogous limit Pi_0=diag(P_star,0) has trace one because L has no l² kernel on a connected infinite graph and B*(L)^(-1/2) is an isometry in the polar sense. There is no use of finite total carrier trace.

If G_D is obtained by deleting edges incident to a vertex of degree>D, mark its absent edges as identically zero on the same original carrier. L_D increases to L in quadratic form (finite-support functions are a form core; one may truncate values at a threshold to get finite support in l²). At fixed z>0 its shifted resolvents converge strongly. The explicit blocks of Pi_z,D then converge entrywise locally to Pi_z: both ordinary-edge endpoints are eventually retained, and the cross blocks use sqrt(z) times the same resolvent. As z decreases to zero the edge block increases to P_star, the ground block tends to zero, and the cross block tends strongly to zero by the isometry identity and spectral calculus. All these projections have trace one, even for finite connected pruned components.

## 2. Conditional projection continuity without normalizing the entire carrier

Here is the needed finite-trace version of the previously audited conditional projection calculus.

Take a sequence of joint locally convergent unimodular laws on a locally finite incidence-site carrier, with projections P_n -> P and equal finite expected site trace p. The carrier can have infinite expected number of sites per vertex. The root owns finitely many sites almost surely. Local convergence together with trace convergence implies tightness of the diagonal mass and squared-row mass: restrict initially to a bounded number of owned sites and a bounded ball, use bounded convergence for their local sum, then exhaust the sites and the ball in the limit. Since P_n²=P_n, the missing squared-row mass is exactly missing diagonal mass. Polynomial products converge locally by the usual successive-radius contraction argument, applying it to finitely many sites in a bounded-size good root ball; mass transport controls the rerooted leakage. In more detail, for a ball of radius r cap its 2r size by M, so each receiving root can be charged by at most M good roots. First choose a large M (local finiteness), then the next radius to control missing squared-row mass. This gives the necessary joint local calculus even when the expected degree is infinite.

For an independent selected set C in the projection DPP, let E_C project onto its actual sites. Mészáros's countable-site independence theorem gives injectivity of P E_C on those sites. The support S=1_(0,infty)(P E_C P) therefore has exactly trace tau E_C by polar mass transport. Its trace is finite since selected intensity <=p. Its local convergence follows from continuous positive lower cutoff f_epsilon(x)=min(x/epsilon,1); the squared-row difference between the exact support and the approximation has expected trace at most tau S-tau f_epsilon(P E_C P), which tends to zero as epsilon decreases. Contributions to the latter trace outside a bounded set of owned sites are uniformly controlled by (P E_C P)/epsilon <=P/epsilon. Thus no approximation to the infinite trace of a full complement is being made. The conditional included projection Q=P-S+E_C has trace p and converges locally/tightly.

Now exclude a dually independent absent set A disjoint from C. Rather than forming the complement projection I-Q (which may have infinite trace), use directly

    Q' = support( E_(A^c) Q E_(A^c) ).

This is the projection onto the closure of the restricted range E_(A^c) range(Q). For a permitted pair the map E_(A^c) on range(Q) is injective: the dual independence says no nonzero vector in range(Q) is supported in A. Its polar isometry thus has initial projection Q and final projection Q', both of finite trace p. The same cutoff argument gives local continuity of Q' (dominating trace by the diagonal of Q, since E_(A^c) is coordinatewise). This is exactly the usual exclusion-conditioned kernel, without subtraction of infinite traces.

For finite reveal sets these Hilbert-space formulas are the standard projection DPP conditioning identities. For infinite permitted reveal pairs, the countable-site finite-reveal squeeze in Mészáros applies in both orders, and they agree by the faithful finite trace p and polar mass transport (both inclusion and exclusion preserve p). Martingale convergence hence gives the actual conditional law. No finite approximant or finiteness of the expected site carrier is used in this step. The exact independent/pair property is the same countable-space result used in [the preceding trace-certified conditional calculus](https://github.com/eliottcassidy2000/math/blob/a553ce4f1da8eb9c21857c84bb02da6d116a78e6/research/dpp-random-past-entropy-unbounded-degree-support-trace.md), rather than an assumed new independence condition.

Applying this to Pi_z,D and Pi_z, or to Pi_z and Pi_0, with independent Bernoulli(t) reveals of ordinary sites, is valid: the trace of the selected revealed site mask is t(1-rho_z,D) or t(1-rho_z), which converges by the vertex resolvent and incidence polar identity. DPP cylinder laws of the reveal-decorated carriers converge by principal minors. Thus the earlier random-past continuity argument gives convergence of conditional probabilities at every fixed local marked site for each t<1.

## 3. Uniform entropy tail from physical parent choices

The remaining problem is summing over the edges of a root when mean degree is infinite. The forest's actual orientation supplies the bound.

All pruned massive forests admit an intrinsic unimodular orientation with outdegree <=1 and each selected edge oriented in one direction (toward its component root). For the unbounded-degree massive forest use a subsequential local limit of these orientation-decorated pruned forests; its ordinary forest marginal is the proven kernel limit. For WUSF similarly use a limit of oriented massive forests. Local finiteness and finite edge marks guarantee relative compactness along these sequences with the common underlying graph law. Outdegree <=1 and the direction of every selected edge survive. No requirement here that an independent end-selection on an infinite component be made.

For an oriented forest let a_uv be the conditional probability given the full graph that u chooses v as parent. Then sum_(v~u) a_uv<=1, and the ordinary edge indicator is a function (indeed the OR) of these two directed indicators. Therefore its binary entropy, also an upper bound on expected conditional random-past entropy, is bounded by

    H(I_uv | G) <= H_2(a_uv)+H_2(a_vu)

using natural logarithms. Likewise

    sum_(v~u) H_2(a_uv) <= log(deg(u)+1)+1,

by adding a null-parent category to the outgoing choice and using -(1-a)log(1-a)<=a. Now restrict the edge sum to a symmetric bad-edge condition, for example at least one endpoint has degree>M in the original graph. Mass transport exchanges the incoming and outgoing sums and bounds the resulting entropy per vertex by

    E sum_(v~o, bad {o,v}) H_2(a_ov).

If the root and all its neighbors have degree<=M this vanishes, while otherwise it is at most log(deg(o)+1)+1. This latter function is integrable by hypothesis, and the indicator of that bad root event tends pointwise to zero by local finiteness. This gives uniform integrability of the entropy tail, independent of z or the pruning threshold or the orientation chosen. On the remaining bounded-degree root edge list, convergence of the conditional probabilities from section 2 and bounded binary entropy gives convergence of the entropy sum; then send M to infinity. The root expectation is never divided by E deg(o).

This proves random-past entropy convergence both for degree pruning at fixed z and for the limit as z decreases to zero.

## 4. Complete massive-to-massless interpolation

Apply the already proved massive identity on G_D, including finite pruned components:

    h_z,D = tau log(L_D+zI) - rho_z,D log z
                                      - E[log |C_D(o)| / |C_D(o)|].

The left side converges by sections 1–3. The trace-log converges by monotone form convergence and the resolvent representation; the upper root integrability follows from spectral Jensen

    <e_o, log(L+zI)e_o> <= log(deg(o)+z)

and lower bound log z. Root densities converge by the shifted resolvent. Finite-component-size events converge locally, and both 1/n and log n/n extend continuously to infinity with value zero. Thus the same massive identity and rho_z=E[1/|C_z(o)|] hold on the original graph, even if finiteness of every massive component is not separately proved.

As z tends to zero, the entropy tends to WUSF random-past entropy by sections 1–3. Lyons gives finite tree entropy and tau log L identity under E log deg(o)<infinity (unweighted, infinite connected). Hence normalized trace-log tends to tree entropy and rho_z |log z| tends to zero by the integrable-log-tail estimate in the first proof. The component correction tends to zero by rho_z->0. This completes the equality at the natural finite-log-degree hypothesis, including nonsofic graphs and infinite mean degree.

## Three historical connections

* [Polar tensor triangle incidence Smith certificate](https://github.com/eliottcassidy2000/math/commit/a653d7adf4944f61d4336ae896cc3727d258957e) retains actual incidence columns and the precise residual torsion rather than an overlarge ambient completion. Here actual incident-edge and ground columns give a unit trace projection, while a generic complement dilation can have infinite trace.
* [Rooted Mersenne swaps and acyclic orientations](https://github.com/eliottcassidy2000/math/commit/2b4146bee9ae07a32d5ba2fb86a61d15e6ef7bd3) keeps the real orientation as an invariant of the allowed move component. We likewise retain each ordinary edge's actual directed owner before summing entropy.
* [October singleton parent multiplicity / cyclic ownership](https://github.com/eliottcassidy2000/math/commit/3bf1a002c94759245c7e451acc6bbdedb27b4c5c) warns that one apparent output can hide many possible named parents. Here the one-outgoing-parent distribution is deliberately counted over its full degree-sized menu, but that menu costs only logarithmically, which is the decisive integrability gain.

This is a candidate answer to the natural finite-tree-entropy scope of Mészáros Question 7.4; not a claim of external publication or of the extended-real infinite-log-degree case. Referee attention should focus particularly on the finite-trace conditional support continuity in section 2 and the massive interpolation from the preceding note.
