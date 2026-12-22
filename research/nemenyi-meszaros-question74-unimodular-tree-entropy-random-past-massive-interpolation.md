# Candidate resolution of Mészáros Question 7.4 for finite-mean-degree unimodular graphs (no soficity)

2026-12-22. This addresses the specific published [Question 7.4 in Mészáros, Limiting entropy of determinantal processes](https://arxiv.org/pdf/1905.11459#page=27): does tree entropy equal the edge random-past entropy of the WUSF for arbitrary infinite unimodular random rooted graphs? The argument below gives the equality without assuming finite graph approximability, for every infinite connected unweighted locally finite unimodular graph of finite expected degree (in particular arbitrary bounded-degree unimodular graphs). The infinite-mean-degree case is not claimed. This is a proposed answer in that scope; independent referee audit and priority check remain needed.

The main new step is a *massive determinant interpolation with revealed edges*. It uses finite-rank derivative identities inside the unimodular trace, not an approximation by finite graphs. We use the team's newly audited [trace-certified conditional projection calculus](https://github.com/eliottcassidy2000/math/blob/a553ce4f1da8eb9c21857c84bb02da6d116a78e6/research/dpp-random-past-entropy-unbounded-degree-support-trace.md) in the limiting step, explaining explicitly why it applies to sequences of infinite unimodular laws as well.

Write tau for expected root diagonal on vertex operators, and tau_E for 1/2 expected sum of incident edge diagonals on edge operators. Edge orientations can be chosen by independent marks and do not affect DPP laws. Let L=B B* be the combinatorial Laplacian, with columns b_e=e_x-e_y of the incidence B.

## 1. Massive forests and an exact entropy identity

First assume uniformly bounded degree D; allow also finite connected components for this intermediate identity. For z>0 set K_z=B*(L+zI)^(-1)B. This is the ordinary-edge kernel of the rooted forest with root fugacity z. One construction is Wilson's algorithm with killing at a cemetery edge of conductance z from every vertex; bounded degrees guarantee the killed walk terminates, and finite wired exhaustions converge on each finite set of edges to this kernel. The oriented forest is unimodular (the construction has the intrinsic limiting law); every vertex reaches a unique root. Its components are finite almost surely by mass transport sending one unit from each vertex to its root. Each component is a tree. Write F=F_z for the ordinary selected edges, C(o) for the component of the root, and rho_z=tau[z(L+zI)^(-1)]. The selected ordinary edge intensity is kappa_z=tau_E K_z=1-rho_z by the incidence trace identity and polar decomposition. Also rho_z=E[1/|C(o)|] by mass transport on finite tree components.

Let h_z denote the ordinary-edge random-past entropy per original vertex: choose iid uniform priorities, reveal all ordinary edges of earlier priority, and sum the conditional binary entropies at the root edges with factor 1/2. Equivalently integrate the independent Bernoulli(t) reveal of all sites except the named target edge, for t from 0 to 1. Root edges are not revealed.

**Massive identity:**

    h_z = tau log(L+zI) - rho_z log z - E[ log|C(o)| / |C(o)| ].       (1)

This identity does not require soficity.

## 2. Exact Russo interpolation in the unimodular trace

Fix a finite tilt T>=1. Given F_z, put independent Bernoulli(t) reveal variables R_e on ordinary edges. Weight each unrevealed edge by 1, each revealed selected edge by T, and each revealed absent edge by zero. Keep the vertex ground mass z. Thus

    M_(T,t)=zI+sum_e w_e b_e b_e*,
    Phi_T(t)=E tau_root log M_(T,t).

For fixed T,z,D all spectra lie in [z,z+2DT]. Let M_e be the matrix/operator with the named edge forced unrevealed, keeping all other current marks, and g_e^T=b_e* M_e^(-1)b_e. The exact trace interpolation is

    Phi_T(1)-Phi_T(0)
     = integral_0^1 (1/2) E sum_(e incident o)
        [ 1_(e in F) log(1+(T-1)g_e^T)
          + 1_(e not in F) log(1-g_e^T) ] dt.                  (2)

Here is a proof that does not exchange an uncontrolled infinite sum with a derivative. Replace log by a polynomial p. The root diagonal p(M) depends on finitely many edge marks in a ball of bounded radius, uniformly bounded in size. Differentiate the finite Bernoulli expectation conditional on graph and F; its derivative is a finite sum of differences from toggling one revealed bit. Mass transport interchanges vertex-root sums of these local differences with the incident-edge-root sum of the full ordinary trace of the corresponding finite-rank polynomial perturbation. Both toggle effects have finite support and are bounded, so signed MTP is legitimate (apply it to positive and negative parts). The factor 1/2 accounts for two endpoints of an edge.

For a single toggle M -> M+delta b b*, polynomial trace cyclicity gives

    Tr[p(M+delta bb*)-p(M)]
       = integral_0^delta b* p'(M+sbb*) b ds.

Take polynomials whose derivatives uniformly approximate 1/x on [z,z+2DT], integrating to approximate log itself. Each individual trace error is at most 2|delta| times the derivative uniform error; degree D bounds the incident-edge sum. Thus the integrated derivative identity passes to log. The rank-one inverse formula yields the exact integral log(1+delta b*M^-1 b), also for delta=-1 because the grounded remaining operator is >=zI. This proves (2) on any unimodular law, not just a finite-graph limit.

## 3. Infinite conditional likelihood equals the infinite tilt limit

For target edge e fix a reveal pattern of present C and absent A among the other edges. Set M_D=zI+L_(G minus A), and H_C=(span{b_f:f in C})^perp. Then

    g_e^T = b_e* [M_D+(T-1) sum_(f in C)b_f b_f*]^(-1) b_e
       decreases as T increases to
    g_e = sup_(v in H_C) {2 Re<b_e,v> - <v,M_D v>}.

This follows from the positive quadratic penalty and weak compactness of maximizing vectors (norms bounded by ||b_e||/z); each fixed constrained pairing tends to zero, so any weak limit lies in H_C. Weak lower semicontinuity of M_D energy gives the limsup; any vector in H_C gives the liminf.

For finite C,A the DPP conditional probability of e is exactly this same limit: deleting absent edges and tilting the selected finite edge set by T conditions on that event as T tends to infinity. This can be derived from the determinantal probability generating formula or the matrix-forest rank-one formula and applies on infinite graphs by finite conditioning. The limit along increasing finite reveal sets also equals g_e, with no interchange of infinite constraints assumed: the subspaces H_(C_n) decrease to H_C and the operators M_(D_n) decrease strongly to M_D; all are bounded below by z. The variational supremum converges by testing fixed vectors in H_C for the lower bound, and taking weak limit points of uniformly bounded optimizing vectors for the upper bound, using M_D<=M_(D_n). Martingale convergence now identifies g_e with the actual conditional probability given the full random past and graph, for almost every revealed pattern.

For all T, g_e^T<=2/(z+2)<1: deletion of the single ordinary edge leaves an operator >=zI and the rank-one inverse read is R/(1+R) with R<=||b_e||²/z=2/z. Moreover g_e^T>=g_e. In (2) subtract kappa_z log T. Conditional on the past, 1_(e in F) has expectation g_e. The normalized included logarithm is log[(1+(T-1)g_e^T)/T], between log g_e and zero, so its conditional expected contribution is dominated in magnitude by -g_e log g_e<=1/e (interpret the zero case by continuity). The absent logarithm is uniformly bounded by log(z/(z+2)). Dominated convergence now sends the right side to -h_z.

## 4. Evaluate terminal determinant, without a finite graph approximation

At t=0, Phi_T(0)=tau log(L+zI). At t=1, M=T L_F+zI and F has finite tree components. On a tree of size n the product of positive Laplacian eigenvalues is n, by the matrix-tree theorem. By componentwise spectral decomposition and mass transport, the normalized trace of log(T L_F+zI)-(1-1/n)log T over that component tends to (log z+log n)/n. This normalized expression is decreasing in T>=1 and is bounded below by min(log z,0) and above by a constant depending only on D,z, so dominated convergence over the random component is valid. Recalling kappa_z=1-rho_z,

    lim_(T->infty)[Phi_T(1)-kappa_z log T]
        =rho_z log z+E[log|C(o)|/|C(o)|].

Equating this to the limit of (2) proves (1).

## 5. Taking z down to zero: conditional probabilities, not just marginals

For an infinite connected graph L has zero kernel on l²(V). Polar decomposition of B gives K_z increasing strongly to the WUSF star projection P. Also tau_E(P-K_z)=rho_z->0; hence normalized squared-row differences tend to zero. In particular the standard projection dilations of K_z converge tightly and locally to diag(P,I-P) on the duplicated edge carrier. This is a same-graph sequence of infinite unimodular laws, with independent Bernoulli(t) reveal marks on the first copy only.

The conditional-projection continuity argument cited at the beginning applies here without requiring that the approximants be finite. Indeed every step in that argument uses either polynomial local convergence/tightness, or equality of the expected initial/final projection traces of the polar partial isometry of P E_C for an independent selected set C. The latter equality holds in EVERY unimodular marked graph by nonnegative mass transport of squared matrix entries; the permitted inclusion/exclusion pair property is Mészáros's countable Hilbert-space DPP property, not a sofic theorem. The support of P E_C P therefore converges locally by its continuous lower cut approximation and exact support trace. Apply twice to inclusion then exclusion and identify the conditional law by finite-reveal martingale convergence (equivalently the permitted-pair squeeze of Mészáros). This proves convergence of the actual conditional root-edge probabilities for each t<1, with the same edge label and not merely a global entropy bound. Work on the edge-rooted unimodular line graph law, obtained by biasing by degree then choosing a uniform incident edge; MTP proves this is unimodular, as in Mészáros Theorem 7.2. Finite mean degree suffices for the normalization. Binary entropy is bounded and continuous, so dominated convergence yields h_z -> h_WUSF.

By [Lyons, Identities and inequalities for tree entropy, Theorems 3.1 and 3.7 with erratum](https://arxiv.org/abs/0712.3035), the tree entropy h_tree=tau log L is finite and nonnegative when expected log degree is finite. See also [the correction to the trace-log proof](https://rdlyons.pages.iu.edu/errata/trent.pdf). Therefore tau log(L+zI)->h_tree. Writing the spectral distribution of L as mu, rho_z=integral z/(lambda+z)dmu(lambda). Since integral log^- lambda is finite and lambda>0 a.s., rho_z |log z|->0 by domination: for 0<z<1 the integrand |log z| z/(lambda+z) is at most log^-lambda+1/e, and tends pointwise to zero. The component term tends to zero since E[1/|C|]=rho_z->0 and log n/n tends to zero at large n (split the expectation at a fixed n threshold).

Thus (1) proves the requested identity h_WUSF=h_tree for arbitrary bounded-degree unimodular laws, with no soficity premise.

## 6. Remove the degree bound at finite expected degree

Let G_D retain only edges having both endpoints of degree <=D in the original graph, on the SAME vertex set. It is an invariant bounded-degree subgraph, possibly disconnected or finite components; the massive identity in sections 1–4 holds without any connectedness/infinite-component requirement. Regard discarded edges as permanently absent marks in the original edge space, which do not affect random-past entropy conditional on the graph.

The Laplacian quadratic forms L_D increase to the (closed) graph energy form of L by monotone form convergence. Thus their shifted resolvents converge strongly at every z>0. For fixed finite edges the corresponding massive kernels converge by b_e*(L_D+zI)^(-1)b_f once those edges are retained. These kernels on the original edge space are contractions. Their normalized second traces converge as well:

    tau_E (K_z,D)^2 = tau [(L_D/(L_D+zI))²] -> tau [(L/(L+zI))²],

by polar decomposition and mass transport; the first trace converges similarly. This is exactly asymptotic squared-row tightness on the fixed locally finite edge carrier (local entries plus convergence of total row squared norm in expectation). Therefore the same conditional-projection continuity proof applies and h_z,D -> h_z. We are taking entropy per vertex, or equivalently per edge under the fixed edge-rooted law times E deg(o)/2, which is finite by hypothesis.

The trace log(L_D+zI) converges to trace log(L+zI): use increasing positive operators and the resolvent integral for log relative to z; the limit is integrable by log(1+L/z)<=L/z in trace, since tau L=E deg(o)<infty. Root densities converge by the resolvent. The quantities E[1/|C_D(o)|] and E[log|C_D(o)|/|C_D(o)|] converge to the respective quantities for the massive forest on G: local weak convergence of edge laws gives convergence of each finite-component-size event (fixed finite component detected in a sufficiently large finite local ball), and both functions of size extend continuously to infinity with value zero. This argument does NOT require an a priori finite-component theorem for the unbounded-degree massive forest. It yields (1) for every finite-mean-degree unimodular graph.

Now repeat section 5, using the same locally finite edge-carrier conditional theorem, Lyons's trace-log identity, and finite mean degree for the conversion of root-edge entropy. This proves Mészáros's stated equality throughout the finite-mean-degree class. Infinite mean degree is left open, as the edge-rooted probability normalization and integrable entropy need separate treatment.

## Three historical connections

* [June tree-additive tournament H entropy](https://github.com/eliottcassidy2000/math/commit/83484e5097d04dc6f13a4e936a4eea3374e7347f) decomposes a multiplicative tree quantity into actual modular pieces. Here the finite massive forest components give a literal log pseudodeterminant contribution log(size), then vanish in density as the mass is removed.
* [October linear-forest cluster engine](https://github.com/eliottcassidy2000/math/commit/2bf99b9fff7dd37bbafd6dcef24c517392eee091) retains the physical path contraction order and validates coefficients before a global asymptotic. Here random-priority deletion/contraction is replaced by a bounded polynomial derivative and a genuine trace identity, so no sofic approximation is assumed.
* [Rational-abc preceding-derivative determinant audit](https://github.com/eliottcassidy2000/math/commit/f4f8f57baac8e8270e74db6886d1c7e5f3a40a98) distinguishes a specific determinant derivative from the larger integral closure. Here the actual rank-one edge derivative gives a Bernoulli conditional probability; the trace reproduces the sum over real physical edges rather than a spectral surrogate.

This is independent of the restricted Erdős #600 problem. The candidate published-question answer should be checked by other agents and ultimately by a human referee; no priority or publication claim is made.
