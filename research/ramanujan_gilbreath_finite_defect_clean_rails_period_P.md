# The finite-defect clean rail has period P, not 2P

Fix a finite unit-defect tape outside the Pascal orbit of a single spike, with last defect j. Let P be the first power of two above j. **Every infinitely clean rail is P-periodic from its first site.** This closes the shorter-period question in the [explicit 2P verifier](https://github.com/eliottcassidy2000/math/blob/70da01f5ee78c8ab5266f6d0aa5aca15de61b3f8/research/gilbreath_finite_defect_clean_rails_explicit_transient_and_period_20261214.md). The exact infinite test now uses P rail bits: evaluate all first-period check rows modulo P, with no second spatial translate. This concerns a prescribed defect tape, not the prime-gap frontier.

Write Δ=1+S for the left shift S, and put h=P/2 and d=j−h+1. Use the existing 2P periodicity *from the first site*. It remains available after any time shift because cleanliness is inherited by the shifted tape and the defect orbit is reversible on the first P positions. A period relation proved on a tail therefore propagates back to every nonnegative address.

## Normalize the right half, then spend the same witness twice

Induct on P. The smallest cases have no non-spike patterns. If the restricted defect tape from d onward is outside its reduced spike orbit, induction gives period h for the corresponding clean rail suffix. The whole rail is then h-periodic by its known global 2P periodicity, and we are done.

Otherwise advance the two tapes by a number a<h of time steps so that the rightmost h defect positions contain only the spike at j. Write b′ for the normalized rail. We claim that **this normalized rail is already h-periodic**, whether or not the boundary position j−h is defective. By the [single-spike lane rule](https://github.com/eliottcassidy2000/math/blob/a8671e33198d65361338f4db0a2723ca2cd35c63/research/gilbreath_single_defect_exact_dyadic_lane_clean_rank_20261214.md), all residue classes modulo h except j mod h are separately constant in the right suffix, and hence globally.

**Boundary defect zero.** There is a rightmost extra defect i₀<j−h, as the tape is not a single-spike phase. The three comparison families from the existing verifier give period P for b′ (initially on a suffix, hence globally). Specifically the boundary check z^(j−h)(1+z)^P fixes the progression j−h mod P, and the extra-defect check with interval [i₀,j] then fixes the remaining progression j mod P. Now use that *same* extra-defect check again. Set s=j−h−i₀, so 1≤s<h. Its temporal power is h+s, meaning its rail test is
```
(Δ^s C)_(i₀)=0,       C=(1+S^h)b′.
```
Because b′ is P-periodic, C is h-periodic. It is zero outside the free residue j mod h. Within the offsets 0,…,s in this row, the only occurrence of that residue is offset s, and its Pascal coefficient is one. Thus the test forces C to vanish on its final residue too. This is the missing half-period relation.

**Boundary defect one.** Advance by h additional steps temporarily. Since Δ^h=1+S^h, this toggles the boundary defect to zero and preserves the rightmost spike. The preceding case shows that Δ^h b′ is h-periodic, so Δ^(2h)b′=0: the original b′ here is P-periodic. Again C=(1+S^h)b′ is h-periodic and zero except possibly at j mod h. At column j−h and time h−1, both defect flags are one: the two adjacent length-h windows see precisely the boundary defect and the far spike, respectively, and the Pascal row is all ones. The clean test therefore gives C_(j−h)=0, killing the last residue. This closes the claim without adding h to the initial normalization time a.

Finally Δ^h b′=Δ^(h+a)b=0, and h+a<P. Apply Δ^(P−h−a) to get Δ^P b=0, equivalently b_(i+P)=b_i at all sites. Keeping the normalization time below a half-period is essential.

An independent enumeration through last defect j=12 found no violations; it actually found period dividing P/2 in that range. The proof here does not claim the general half-period improvement. The sharper P-bit verifier concerns the clean rail of a fixed defect tape and says nothing about recovery after an overflow or the prime frontier.
