# Plasma weighted precision distance: a joint residue/increment constraint

Source: [actual sparse-values Steps 2–7](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L1145-L1570). This replaces the binary observed/unobserved distinction by the actual depth of coincidence at all coordinates. It suggests a way to use higher additive relations to trim diagonal-heavy moment supports rather than raising the moment order. No new numerical moment certificate is claimed.

## The weighted distance theorem

Use the same retained family, near-minimum times, common counts and B=floor(bm) as the source. Write F_i=F(τ_i), h_i=inf_{t≥τ_i}F(t), d_i=h_(i+1)−h_i, H=h_(n+1). All indices 1 through n+1 are used below, not an observation sublist.

For two distinct starts x,x', define xi_i=y_i(x)−y_i(x'), Xi_i=xi_i/L_i, and l_i=v_i(x)−v_i(x') for i≤n. Put
    B_i=min(B,v2(xi_i)),     v2(0)=+∞,
    κ_i=m^(-1)log_2(1+|l_i|),
    t_i=[d_i−max(ε,κ_i)]_+.
For every fixed profile and K, uniformly over all such pairs,
    sum_{i=1}^{n+1} B_i/m + sum_{i=1}^n t_i
        ≤ 1+H+(n+1)ε+o(1).                      (1)
The terminal symbol was fixed in the construction, so B_(n+1)=B. This uses the actual signed increment difference, even when neither full symbol agrees.

Proof. Suppose a fixed positive margin above (1) holds along infinitely many m. At 2 we have |Xi_i|_2≤2^(−r_i−B_i); at 3, |Xi_i|_3≤3^a_i. The real terminal norm is ≤2^((1+o(1))m). For every i<j, irrespective of symbol equality, increments from r_i onward give
    |Xi_j−Xi_i|≤2^((−h_i+o(1))m).
On the other hand the source's symbol estimate gives the stronger bound with exponent −h_(i+1)+max(ε,κ_i)+o(1), even for nonzero increment difference; the remaining future increments have exponent at most −h_(i+1)+ε+o(1). Take the better of the two, namely s_i=h_i+t_i≤h_(i+1):
    |Xi_j−Xi_i|≤2^((−s_i+o(1))m).
The source product over all n+1 indices, coordinate forms at 2 and 3 and successive differences and terminal coordinate at infinity, is consequently at most
    2^[ m(1+F_(n+1)+sum_{i≤n}(F_i−h_i)−sum t_i)−sum B_i+o(m) ].
Since F_i−h_i≤ε, (1)'s violation makes this ≤2^(−γm) for fixed γ>0.

Assume none of the Xi_i vanishes. Apply the source Subspace-Theorem elimination ledger, with the actual B_i in the 2-adic factor and s_i in the real difference bound. In deleting an immediate predecessor i of the last nonzero relation index j, the combined exponent change is
    r_i+B_i−θ a'_j +m s_i
      ≤ −(B−B_i) − m(h_(i+1)−s_i)+o(m) ≤ o(m),
where a'_j is the first count of j's current group, satisfying a'_j≥a_(i+1). This is nonpositive at the leading scale and preserves the strict saving after finitely many deletions. The norms of cleared vectors remain bounded exponentially as before; the forms never depend on B_i or κ_i. Thus after the same fixed rational relation extraction, a singleton nonzero integer contradicts the product formula. At least one Xi_i must therefore be zero.

Finally one zero is enough for the present claim, without any forward propagation or observation-gap restriction. The source affine estimate gives W_i(x)=x+O(2^o(m)), so Xi_i=0 implies |x−x'|≤2^o(m). The first symbol was fixed, so x−x' is divisible by 2^B. This forces equality, contrary to distinctness. The infinite-sequence contradiction proves the uniform o(1) formulation. This is ineffective, as the original proof.

A version for equal-size signed sums of coefficients of total l1 at most 2^(δm) holds with an extra (n+1)δ on the right and κ_i defined from the actual signed increment sum after separating its coefficient-budget scale. More directly use s_i=max(h_i−δ,h_(i+1)−max(ε+δ,κ_i)); the same product proof works with s_i≤h_(i+1), terminal exponent 1+δ, and initial fixed residue forces a zero start sum when δ<b. The pair formula above is the clean form used next.

## Tilted projection moment

In the source's bipartite graph, take a pair of distinct left vertices sharing a right neighbor. The corresponding two retained vectors agree on the whole right side R. For each coordinate put
    c_i(u)=min(B,v2(h))+m[d_i−max(ε,m^(-1)log_2(1+|l|))]_+,
where u=(h,l) is a symbol difference, and the valuation of a residue modulo 2^B is truncated at B. Right coordinates all have the constant cost c_i(0)=B+m[d_i−ε]_+. The terminal contributes B. Thus every nonzero left difference obeys
    sum_{i∈L} c_i(u_i) ≤ R_L
with R_L=m(1+H+(n+1)ε)+o(m)−B−sum_{i∈R} c_i(0).
Any additional fixed left positions may also be removed and their constant costs subtracted.

Let N_i(u) count symbol pairs with difference u, J0=12 lists per side, M0 the original completion multiplicity. For every η≥0 the source Holder calculation now gives the exact type of bound
    P_L ≤ |V_L| + 2^(η R_L) M0
            product_{i∈L} (sum_u N_i(u)^J0 2^(−J0 η c_i(u)))^(1/J0).
Indeed identical left pairs contribute at most |V_L|; for each nonzero difference multiply by 2^(η(R_L−sum c_i))≥1, then use the same Holder inequality and at-most-M0 list projection multiplicity. There is a symmetric right expression. The graph edge count is still bounded by sqrt(P_L P_R).

This is a legitimate moment **penalty for high precision coincidence**, retaining both residue and real increment differences. It does not silently discard diagonal local terms; the global diagonal pairs are explicitly counted. If graph degree is exponentially large, the diagonal term is negligible compared with the actual pair count, or else the edge count is already bounded by the side size times a subexponential factor.

On H=0 all d_i=0, so c_i(u)=min(B,v2(h)). If one whole side agrees, the average allowed extra low-bit agreement on the opposite side is approximately B/12 at the source's near-threshold nB≈24m/13: the right consumes ≈12m/13, leaving ≈m/13 for ≈12m/(13B) opposite coordinates. This excludes an entire high-coincidence support regime, not just the exactly zero h=0 case. A useful next target is a depth-weighted analogue of the source correlation supersolution for sum_h Γ(h;z)^12 2^(−12η min(B,v2(h))). The existing certificate bounds the η=0 case, not the improved η>0 exponent. The penalty and its global prefactor must be optimized together.

## Crosswalk

- [Near-minimum energy transfer](https://github.com/eliottcassidy2000/math/commit/50d80454cb2d7c76a74b7704d7f637ad17942af2) relates actual start-sum representations to observation-sum representations.
- [Moment-tail decomposition](https://github.com/eliottcassidy2000/math/commit/eb365f33823562e249ac53b0e32b43e9775f7301) isolates support lanes rather than simply increasing moment order.
- [Dyadic duration stationary phase](https://github.com/eliottcassidy2000/math/commit/ab9b061e903d847a24d3eb38e3284c4d12dc4585) shows why finite parity overlap retains valuation and phase information, but it is a different physical model.
- [Coincident-channel linear certificate](https://github.com/eliottcassidy2000/math/commit/5c4217b4af23dcc5e425eda57cc4929e769d8488) retains named relations instead of independent coincidences.

The point is a new deterministic constrained support estimate before applying the analytic moment bound. A stronger uniform distinct-image exponent or the Collatz conjecture does not follow without a new actual weighted-moment estimate.
