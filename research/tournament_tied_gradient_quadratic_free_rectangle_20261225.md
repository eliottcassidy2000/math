# Direct lattice concentration for tied Hamilton flips: a quadratic-free cross rectangle
2026-12-25. Answers Hadamard's request for an improved neutral-rate bound (Slack 1798209028.351129), combining [exact tied derivative](https://github.com/eliottcassidy2000/each-problem/commit/fab828ef487aef7bad49f545c6e3dae882818c8d) and the [conditional CLT](https://github.com/eliottcassidy2000/math/commit/de921378893786754370da50a858db6497a649c0). All probabilities below refer to the uniform labelled tournament, conditioned on the two marked rows having equal scores excluding the marked arc. No deterministic neutral-fiber inference.

**Theorem.** The unscaled quartic bracket Y=Q−AU−K satisfies
sup_t P(|Y−t|≤w | tie) ≤ C(1+w/√n)/n + e^(−cn)
for all w≥0. In particular its exact atom is O(n^−1). Using the known hypercontractive bound on the actual high-degree derivative remainder gives
P(ΔH=0 | tie) = O(n^−1/2 (log n)^4),
improving the previous O(n^−2/5). The actual full-gradient atom may be much smaller; this is not a local limit.

## 1. A literal quadratic-free rectangle

Let m=n−2; as before a_i=S_ui,b_i=S_vi,L_i=b_i−a_i, ΣL=0, A=Σa_i=Σb_i. Let P={i:L_i=2}, M={j:L_j=−2}, O={i:L_i=0}. Denote remaining skew arc matrix R, r=R1.
Q=ΣL_i(r_i²−(Rr)_i), U=ΣL_i r_i, K=Σ_(i,j)(b_j a_i−a_j b_i)R_ij.
Wedge coefficient with center j and neighbors i,k is 2L_j+L_i+L_k. In particular two edges of the rectangle P×M meeting at a vertex have zero quadratic coefficient: their center has L=±2 and both other endpoints ∓2. Vertex-disjoint rectangle edges never form a wedge. Thus after conditioning on all remaining signs outside P×M and the two original rows, Y is affine linear in the independent fair rectangle signs.

Orient those signs from i∈P to j∈M. The linear coefficient contributed by Q is
u_i+v_j,
u_i=4Σ_(k∈P\{i})R_ik+2Σ_(k∈O)R_ik,
v_j=4Σ_(k∈M\{j})R_jk+2Σ_(k∈O)R_jk.
This follows by reading wedges centered at i and j with the correct skew orientation. U contributes 4 on each rectangle edge. The term K vanishes on that rectangle, since a_i=−b_i and a_j=−b_j there. So exactly
Y=Y_0+Σ_(i∈P,j∈M) (u_i+v_j−4A)R_ij,
where Y_0 and all coefficients depend only on the fixed signs. This is an exact cancellation, not a decoupling inequality.

## 2. Many genuinely large linear coefficients
On the tie, |P|=|M| and with probability 1−e^(−cn), both have size ≥c n and |O|≥c n. Indeed before conditioning the counts have exponential concentration around m/4,m/4,m/2; the tie costs only Θ(n^−1/2). Fix rows on this typical event. Pair off disjoint vertices of P. Conditional on the signs internal to P, for different pairs (i,i') their differences u_i−u_i' are independent shifted sums of 2|O| fair signs times 2. The shift is arbitrary. The maximum atom of the fair sum is O(n^−1/2) by the central binomial bound, and the probability of falling in any interval of length 2η√n is ≤Cη+O(n^−1/2). Choose an absolute small η, then for every pair P(|u_i−u_i'|≥η√n)≥1/2. Chernoff gives at least c'n such pairs with probability 1−e^(−c''n), uniformly in the fixed shift. The selected P×M signs are independent of all of this.

For every such pair and every j∈M, the coefficients c_ij,c_i'j differ by u_i−u_i'. At least one has |c|≥η√n/2, regardless of A and v_j. The pairs are disjoint. This supplies ≥c'''n² independent rectangle signs with coefficient magnitude ≥η√n/2. No Gaussian approximation or typical bound on A is needed.

## 3. Direct Littlewood–Offord
Fix all other signs. For independent fair signs with N coefficients of magnitude ≥b>0, any interval of length <2b captures at most binom(N,floor(N/2))/2^N=O(N^−1/2) mass. Proof: absorb coefficient signs, represent each outcome by the chosen subset; two distinct comparable subsets differ by ≥2b, so the captured subsets form an antichain. Sperner then gives the bound. Partition a window of length 2w into O(1+w/b) such intervals. On the good rectangle N≥cn², b≥c√n, giving the uniform bound O((1+w/√n)/n). Add the exponentially rare events. In particular w=0 gives O(1/n) for the quartic bracket's own exact atom.

## 4. Transfer to the full edge flip
On tied rows the actual derivative is 2Y/(n)_4 plus a remainder. The peer's all-shell derivative audit and hypercontractive estimate (Slack 1798209028.351129) give, except probability O(n^−B) for any fixed B after conditioning,
|remainder| ≤ C_B n^−3(log n)^4.
For completeness, the tie-cancelled degree-five polynomial agreeing with the derivative's six-shell remainder has unconditional L² norm O(n^−3); all other degree-five terms do as well. Higher even degree 2r derivative energies are O((2r/n²)(Ce²/n)^r). With p≈C_B log n, hypercontractivity multiplies the RMS by (p−1)^((2r−1)/2), so the summed norm is O(n^−3(log n)^4) and Markov removes the conditional polynomial loss (tie probability Θ(n^−1/2)). This use of the tie-cancelled polynomial is essential.

If the exact flip is zero on that event, |Y|≤C_B n (log n)^4 using the exact quartic prefactor. Apply the just-proved small-ball bound. This yields O(n^−1/2(log n)^4). It only transfers an interval of this width; it does not transfer the O(n^−1) exact atom of the quartic bracket to the full flip.

## Archive dictionary
[Bradley–Terry score gradient and co-occurring edges](https://github.com/eliottcassidy2000/math/commit/f64c28c) motivates the signed field; [named even-path shell](https://github.com/eliottcassidy2000/math/commit/509de8a2a82d242a1f82c7f4cce6c79038f79d88) retains wedge coefficients; [March signed succession overlap](https://github.com/eliottcassidy2000/math/commit/e2b8f2fd09715bbb46f0fc8f9ac76a7cc23f109d) distinguishes compatible pair support from a canceled one. The amphicheiral P×M rectangle exists because the two actual marked rows expose values +2 and −2, exactly cancelling the middle/end coefficient. Compare old binary matrix–tournament dictionaries: the rectangle is not the reflexive or antireflexive diagonal but a physically determined two-shore submatrix. This is useful small-ball information only after retaining the named signs.
