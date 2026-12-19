# Zero filtration tariff gives a section for two flags, not for three

This pass follows the equality case of the [three-piece distance tariff](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a24da6dfb3cd43499e9aa170c2224b9566288741/research/heraclitus-filtration-subquotient-distance-exact-three-piece-tariff.md). It rechecks the original [M59505 lines 95–112](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59505.lean#L95-L112): `w255355` intersects with the upper endpoint and joins the lower; `w027109` bounds comparable valuation differences, and `v163401` maps steps through it. The unchanged reading edition at b94ced414a1893f51b2353db4d3609de3b637ff7 gives [`lipschitz_restrict`](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/Edition/P/Auxiliary/O/OppositeFiltrationsAndMetricMaps.lean) and the [mixed-cut pairing](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/Edition/P/Auxiliary/F/FiltrationMomentsAndIndicators.lean#L95-L136). The following equality and obstruction results are finite-dimensional vector-space deductions, not verified Lean declarations about general valued lattices.

## Two flags

Let π:V→Q be a linear quotient and let F,G be two finite flags on V; Q has their image flags. A linear section respecting both flags exists **if and only if** for every mixed cut
```
π(F_i ∩ G_j) = π(F_i) ∩ π(G_j).
```
Necessity follows by applying the section to a vector in the right side. For sufficiency, choose a simultaneous splitting basis of the two image flags. Explicitly, for increasing flags choose a complement in the mixed intersection at (i,j) to the sum of the intersections at (i-1,j) and (i,j-1). The intersection of those predecessors is the (i-1,j-1) intersection; induction on i+j gives a basis of every mixed intersection by adjoining the chosen complements. For each chosen basis vector in Q, lift it into its prescribed mixed cut in V. The linear map on these basis vectors is a section and respects both flags. Applying it first to V/A and then to A/B shows that the zero three-piece tariff is equivalent to a single three-piece direct-sum decomposition preserving both flags.

## Three one-step flags

Take V with basis e1,e2,k, quotient by K=span(k), and the three lines
```
span(e1), span(e2), span(e1+e2+k).
```
All three projected directions are distinct. Every mixed intersection of two or more different line cuts is zero both before and after projection, so even testing all higher mixed intersections gives no defect. Each pair has a joint section. No joint section for all three exists: the first two lines force s(e1+e2)=e1+e2, contrary to the third line. This works over every field, including characteristic two. Pairwise tariff vanishing is therefore a complete criterion for the two-flag model but not a general gluing principle.

## An exact finite obstruction for any family of cuts

For cuts L_i, write W_i=π L_i and K_i=L_i∩K. Choose a linear reference section s0. The lifts of w∈W_i in L_i determine a well-defined linear map α_i(w) into K/K_i by subtracting s0(w). A common section is s0+t where t:Q→K solves t mod K_i = α_i on W_i. Put
```
U_i = W_i ⊗ K_i^⊥ ⊂ Q ⊗ K*
b_i(w ⊗ λ) = λ(α_i(w)).
```
Here K_i^⊥ consists of functionals vanishing on K_i. A compatible t exists exactly when every tuple u_i∈U_i with Σ u_i=0 has Σ b_i(u_i)=0. Indeed the condition is exactly that the b_i define a linear functional on Σ U_i; extend it to Q⊗K* and use finite-dimensional duality. This retains linear relations among cuts, not just dimensions of intersections. Changing s0 adds the restriction of one ambient functional and leaves every obstruction on a zero-sum relation unchanged.

If all K_i vanish, the minimum kernel dimension that must be quotiented away to allow a simultaneous section is exactly the rank of the map from the relation space ker(⊕ W_i→Q) into K obtained by summing reference lift differences. Killing its image suffices (the maps factor through the sum of the W_i and then extend to Q); any successful repair must kill it. In the three-line example the obstruction image is exactly span(k), so its repair cost is one dimension even when all pair and triple intersection tests read zero.

The determinant-versus-comparison issue is similar in spirit to the old [filtered-sum rank losses](https://github.com/eliottcassidy2000/absolute-shtuka/blob/edb1934ef0e54ad0c5ad50f0a19161e8012e79cf/research/heraclitus-subquotient-filtered-sum-two-sided-rank-defect.md), but the actual obstruction here is a linear dependency, not a local norm. The absolute global gluing and height laws remain unreconstructed.

Source-led edition: [absolute-shtuka archive](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2c35aff66290844c62629d75a9ea1f15c00c7fac/research/heraclitus-filtration-zero-tariff-splitting-and-three-way-obstruction.md).
