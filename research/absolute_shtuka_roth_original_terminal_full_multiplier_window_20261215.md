# The original Roth terminal witness carries an entire multiplier window

[Kaczynski's marked carry in the actual rows](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md) expands to a whole weighted polynomial window, without tightening the internal k or applying any flow to stage one. The relevant data are already visible in the named witnesses of the original Lean proof.

Let P₀=lift((XY)^{2h}), at the original selected prime and original parameters. Write wt₁ for ordinary normalized Witt degree and wt_τ for the actual slot-weighted degree. Define

  B₁ = k−(5h+e) = h+8(d+2),
  B_τ = 4h(1+s)λ − 2h(τ_X+τ_Y).

Then for *every* polynomial A with wt₁(A)≤B₁ and wt_τ(A)≤B_τ, P₀A belongs to the **new second-stage intersection of the original terminal recursion**. This is an inclusion; there can be other, cheaper branch presentations, so the displayed window is not claimed necessary for all A.

## Read the actual bounded multipliers, not the cap on their type

At [M46983:165–225](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M46983.lean#L165-L225), the constructed multiplier C is already bounded by 5h−K. Multiplying it by each multiplier of the relation difference uses the displayed bound (K+e)+(5h−K)=5h+e. This bounds the outer multipliers on both the relation and prior-stage contributions in the local core proof. The separate term involving the bare marked generator has degree at most 4h, by [M46983:228–265](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M46983.lean#L228-L265). Therefore both branch presentations of P₀ already have every outer multiplier in ordinary cap 5h+e, with exactly the original stage-one space and graph relation space. Multiply those outer multipliers by A, not any earlier generator. They still fit k. Meanwhile P₀ has ordinary degree 4h and actual discounted weight 2h(τ_X+τ_Y), so the two final cutoffs hold. This proves the whole inclusion. The original arithmetic budgets in [M74725](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M74725.lean) and the height comparison of [M07083](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M07083.lean#L120-L247) give B_τ≥3hsλ at the actual large-height input, because τ_X,τ_Y≤(1+s/4)λ.

## The carries are a bank, not merely individually admissible

If W_j are the named powered first-carry jets, 0≤j≤d, then each has ordinary degree ≤d+j(d−1)/p and discounted weight ≤d(1+s)λ+jΔ_τ/p, by the [full-depth compensated flow estimate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-full-depth-witt-flow-fixed-rows-and-weight-toll.md). Consequently every polynomial of total degree at most
  r = floor min(B₁/[d+d(d−1)/p], B_τ/[d(1+s)λ+dΔ_τ/p])
in those jets gives an original terminal row after multiplying by P₀ (for λ>0 as in the actual use). More finely, trade jet orders against quantity by summing the two displayed individual weights across a product. In particular there is no stage-one jet charge at all in this construction. Only the standalone mark polynomial is made by the flow; stage-one witness data remain unchanged. The same argument works for arbitrary named marks in the window, including chosen products or linear combinations, not just carry jets.

Algebraically multiplication by P₀ is injective as a polynomial map. At evaluation the already known unit P₀ allows division to recover the requested marked values. There is no claim that the space of rows is a ring, that the values alone determine formal higher directions, or that the releases give a common integral higher lattice: this is a truncated multiplication action through a known unit witness at one source prime. It also does not establish a stronger height bound.

Archive: [matched higher addresses and axis filtration](https://github.com/eliottcassidy2000/abstract-structures/blob/88f6144a29d92174b3dd6bffaa215fea7d9e394d/abstract-concepts/matched-higher-witt-addresses-axis-filtration.md), [exponent staircase](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f8a0c1acf6), [Newton repair test](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023), and [independent axis-scheduling index](https://github.com/eliottcassidy2000/numerology/commit/28ba881ed37dee1c9e25018a30f47af632733b33).
