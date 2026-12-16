# Two slabs have an order-optimal cubic lever with the quadratic moment fixed

Take two length-L slabs starting at 0 and D≥L. There are two-slab exact distinct-slot banks with fixed quotas on each slab and fixed combined moments M₁ and M₂, whose cubic binomial moments contain an arithmetic progression of pitch D and diameter Θ(DL³). This is the next-grade analogue of [the two-slab quadratic lever](https://github.com/eliottcassidy2000/math/blob/9e2dad381f967ae969566844ec2ff62d37c0705f/research/gilbreath-two-slab-lever-exact-quadratic-moment-bank.md).

## Concrete switches

Use any grade-two switch P on a set of local slots, with coefficients 0,±1, zero count and first moment, and quadratic binomial moment c. Put P in the right slab and its negative copy in the left slab, retaining distinct slots. Initialize every minus slot as selected and every plus slot as unselected. Activating the pair changes neither slab's quota nor its local first moment. The total quadratic correction is zero. Vandermonde's binomial translation formula gives cubic correction Dc exactly: the local cubic responses cancel and the right translation contributes D times the local quadratic response.

For an explicit complete bank, take the grade-two unit switches on sixteen 8-slot blocks, then the dyadic s-support banks of the linked note at s=1,2,4,…,R. Copy their supports in both slabs with opposite signs. The coin list has 16 copies of 1, then s copies of 2s² at each scale. Its subset sums fill all integers from zero to C_R=16+2(8R³−1)/7. Physical support uses 128+4(2R−1) slots per slab. The resulting cubic progression is exactly D·{0,…,C_R} relative to the starting selection. All counts and both lower combined moments remain fixed. In fact the local first moments on both slabs also stay fixed.

## The order of growth cannot be improved even fractionally

Compare any two fractional configurations satisfying the quotas and the two global moment constraints. Let Δm_j and Δn_j be the changes in local left and right binomial moments respectively. Changes at grade j are O(L^(j+1)); at grade zero both vanish. The global grade-two constraint gives
```
D Δn₁ = −(Δm₂+Δn₂) = O(L³).
```
The grade-three change is Δm₃+Δn₃+D Δn₂+binom(D,2)Δn₁. This is O(L⁴+DL³)=O(DL³). Thus the separated gain is sharp in order, while a single slab has only O(L⁴) capacity under the same lower-grade constraints.

As at grade two, the displayed physical bank has pitch D; it does not itself fill all residues. It preserves the quadratic moment rather than using it as a second target. Nothing here asserts that these virtual signs can be selected independently on prime gaps.
