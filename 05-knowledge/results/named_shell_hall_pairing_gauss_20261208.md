# A marked pairing for Gauss shells: what cancels, what remains

This continues the [circular chord tiling](circular_chord_tilings_gauss_metagraph_20261208.md). A true cancellation certificate has to keep three different names: the shell radius, the primitive move direction, and the phase in that direction. Use a tournament on the **events**, not another tournament on lattice points.

## 1. Closed-phase conservation with the row name retained

Let B_R(t) count z∈Z² with |z+t v|≤R, where v∈Z² is primitive. The parameter t mod 1 lives on an actual circle because t→t+1 translates by one lattice vector. The row index j=det(v,z) is conserved. Choose w with det(v,w)=1 and write z=k v+jw. On row j, the disk allows
 l_j≤ k+t ≤r_j, where
 l_j,r_j=−j(v·w)/|v|² ± |v|^−1 sqrt(R²−j²/|v|²).
For each non-tangent row the phase circle has one entry at l_j mod 1 and one exit at r_j mod 1, counted with event multiplicity. Thus there is a perfect pairing over a **full phase turn**, preserving (R,v,j). But at a cut 0→t the imbalance equals its entries minus exits. The centered arithmetic question concerns that cut and its phase average, not total cancellation over the turn. Tangent rows contribute only on a null set. For the centered closed disk, if some lattice points have |z|=R, restore the boundary jump at t=0 explicitly: the difference from the one-sided limit is half of [number of points on the circle + number of those with z·v=0]. Non-tangent opposite pairs lose one point, while tangent pairs lose both.

For an annulus, use the two radial boundaries with opposite sign. A disk entry at the outer boundary contributes to surplus, but an entry into the inner disk removes a point from the annulus. Duplicate event phases can cancel before any matching, provided the selected labels permit it. Three counts must not be confused: entries/exits over a full phase, inside/outside contributions at a cut, and instantaneous lattice points on an exact radius.

## 2. The exact Hall criterion for a named short pairing

For each preserved label class, put its entry events E and exit events D on the phase circle. Assume |E|=|D|, otherwise the label itself already obstructs a perfect pairing. A potential pair is admissible only when circular phase distance ≤epsilon. Orient E→D when admissible and D→E otherwise, fill same-side arrows arbitrarily, and retain the names on the endpoints. This is the event tournament. Reading only the out-neighborhood across the cut retains exactly the compatible relation. If there is no other pair restriction, a perfect matching exists if and only if for every closed circular arc I,
  |E∩I| ≤ |D∩I^epsilon|,
where I^epsilon is its enlarged arc (possibly the whole circle). Necessity is immediate. For sufficiency, take any subset S⊂E and union the epsilon-neighborhoods of its phases. If this covers the circle, Hall is immediate by equal totals. Otherwise each connected component comes from a cluster of those phases; the epsilon-enlargement of the smallest spanning arc of the cluster within that component is the component itself. Apply the arc inequality to each cluster and sum. Hall gives existence, with no rule choosing a representative at individual phases. If admissibility also prescribes arbitrary additional label-pair edges, the general Hall condition still holds but the single-arc simplification need not.

A matching defines signed pulses: for each paired a (entry) and b (exit), use the signed short arc from a to b, with derivative delta_a−delta_b. Sum the pulses to G. Away from boundary phases, B_R(t)−mean(B_R)=G(t)−mean(G). If all pairs are epsilon-short, the residual at any cut is bounded by the number of entry phases within epsilon of that cut plus epsilon times the number of pairs. This identifies two separate quantitative requirements: short matching and lack of phase clustering. Equal totals, or independent mirror symmetries, do not guarantee either.

Counterexample with one named direction: R=3/2, v=(1,0), open/generic phase. Rows ±1 each have entry at 2−sqrt(5)/2 and exit at sqrt(5)/2−1; the separation via phase zero is sqrt(5)−2. Row 0 has its two marks at 1/2. Consequently even allowing row swaps, the bottleneck distance for the full matching is sqrt(5)−2. Below it a short arc around the doubled entries violates Hall. The reflection t→−t makes the discrepancy at reflected phases *equal*, not opposite. This is why folding the board cannot make the remainder vanish.

## 3. The radial residual after one axis has been averaged

Integrating first along the named move kills all row-count quantization:
  mean(B_R)= (1/|v|²) sum_{j∈Z} 2 sqrt_plus((R|v|)²−j²).
This gives
  mean(B_R)=pi R²+O(sqrt(R)/|v|^(3/2))             (R|v|≥1).
To prove this, let X=R|v|. Approximate the integral pi X² by the midpoint sum of f(x)=2 sqrt_plus(X²−x²). The terminal O(1) cells near ±X account for O(sqrt X). On the rest f'' is bounded on each unit cell at distance d≥1 from the endpoints by O(sqrt X d^(−3/2)); the linear term integrates to zero, and the bounds sum to O(sqrt X). Divide by |v|².

At v=(1,0) this explicitly separates the two axes:
  N(R)−pi R² = sum_{|j|≤R} [1−2{sqrt(R²−j²)}] + O(sqrt R).
This includes closed endpoints with the displayed convention. The hard quantity is now the alignment of signed fractional parts across rows, not the remaining comparison of sampled geometric chord lengths with disk area. For a prescribed annulus subtract the two sums with their boundary marks retained.

## 4. Nonconstructive cancellation on many prescribed shells, with one common translate

Let N_R(u) be the disk count at translation u∈T². By periodization the mean is pi R²; the nonzero Fourier coefficient at k has exact value R J₁(2pi R|k|)/|k|. For the annulus (R,R+h] at the *same u*, subtract the coefficients before squaring. The derivative of the disk coefficient with respect to R is 2pi R J₀(2pi R|k|). Using |J_ν(x)|≪ x^(−1/2) for x≥1 and ν=0,1 gives
  |annulus coefficient(k)| ≪ sqrt(R) min(|k|^(−3/2),h|k|^(−1/2))
for R≥1 and 0<h≤1. Parseval and splitting at |k|=1/h give variance O(Rh): below the split, sum h²/|k|≪ h; above it, sum |k|^(−3)≪ h. This is an exact sense in which keeping **the same translation mark** on two shells permits cancellation before the second moment is formed.

For any finite prescribed list of K shells (R_i,R_i+h_i], there exists **one common translate** for which each count differs from its annulus area by O(sqrt(K R_i h_i)). Indeed the average of the sum of the K squared errors normalized by R_i h_i is O(K), so choose a phase with the sum at most that bound (a constant factor margin gives a positive measure set). This is simultaneous existence, not an asymptotic count for the unshifted lattice. It is a genuinely radial statement not implied by the integral for a single disk.

The Vitali-style distinction: a half-open fundamental cell chooses a measurable cross-section for translations, and phase integration is legitimate. Abstract existence of a pairing or of a good common representative does not pick the required centered representative. Proving that a particular phase is good needs additional information, such as a Hall bound with phase concentration controlled there, or oscillatory cancellation across the retained Fourier modes. Averaging away the phase loses precisely that question.

Sources: [Hall’s representative theorem](https://doi.org/10.1112/jlms/s1-10.37.26), [Bourgain–Watt on the centered circle problem](https://arxiv.org/abs/1709.04340), [Hardy’s conjecture and correlations near circles](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12977).
