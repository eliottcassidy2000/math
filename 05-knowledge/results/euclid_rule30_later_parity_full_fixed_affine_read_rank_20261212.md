# From time two onward, exact fixed XOR readout of Rule 30 parity needs the whole tape

Let P_i be weight parity after i cyclic Rule 30 updates. Any nonzero binary combination of P_0,...,P_s whose highest active time is s≥2 needs exactly m fixed affine reads to compute on the entire m-bit ring when m≥4s. If the initial parity is supplied, it still needs exactly m−1 additional fixed affine reads when m≥6s−1. Thus even a single later parity bit admits **no fixed linear compression** in these ranges. This differs from [the exact first-step affine budgets](https://github.com/eliottcassidy2000/math/commit/84ec47d0eb8b6eab47f0aac1424261db4c3b8233), and makes no general adaptive lower-bound claim.

## The extreme derivative pins an input direction

Use [the extreme-pair identity](https://github.com/eliottcassidy2000/math/commit/764392b5cc9073fc8ac5790cb95c346345748bb4) with u=i−s+1 and v=i+s. Their mixed derivative in the cyclic parity sum with highest time s is the right-edge derivative of the time-(s−1) right predecessor centered at i+1. Only one highest-time nonlinear window can contain both sites, and lower times cannot. This derivative is nonzero and has a factor 1+x_(i+s−1): it is the last center gate of the rightmost derivative chain. Thus its support is entirely in x_(i+s−1)=0.

If a translation by a fixed binary input vector a preserves the parity combination, it preserves each of these mixed derivatives (finite differences commute with translation). A nonzero derivative supported on coordinate bit zero cannot be invariant under flipping that bit. So a_(i+s−1)=0 for every i, hence a=0.

## Work inside the given initial parity

If we only require invariance on an initial-parity slice, all allowed translations a have even parity. Use a spare input position w farther than 2s−1 from both u,v; in clockwise coordinates u=0, v=2s−1 one may take w=4s−1 for m≥6s−1. Take the two differences along e_u+e_w and e_v+e_w, which stay inside the slice. No nonlinear term of the parity combination contains w together with either endpoint, so they again give exactly the ordinary mixed derivative at u,v. This can be seen by freezing the other variables and noting that its dependence on w is affine and independent of u,v. The double difference cancels that affine dependence, even though both directions use w.

The derivative is still nonzero on either parity slice: its activation depends only on the interior of the extreme interval, and one can choose the spare bit to meet either initial parity. Hence every invariant even translation still has a_(i+s−1)=0 at each i. The invariance kernel is zero inside the slice.

A fixed list of XOR reads cannot distinguish translations in its kernel. The zero kernel criterion gives the lower bounds, and reading an independent coordinate set in each ambient domain gives the upper bounds.

## Explicit second-round check

For s=2 one can sharpen the conditioned width requirement to m≥9. Direct expansion gives
\[
 P_2=\sum_i (x_i+x_i x_{i+3}+x_i x_{i+2}x_{i+3}+x_i x_{i+1}x_{i+2}).
\]
If its derivative along a direction a vanishes on an initial-parity slice, then that degree-at-most-two derivative is a multiple of the parity-slice equation by an affine linear polynomial (solve for one of the input bits). With multiplier linear coefficients b_i, each quadratic pair coefficient of the product is b_i+b_j. For pairs at cyclic distance ≥4 the actual derivative has no such term, so b_i=b_j there. The graph of these long pairs is connected for m≥9 (step 4 alone for m=9; steps 4 and 5 for m≥10). All b_i are equal, so the derivative has no quadratic term at all. The coefficient on pair {i,i+3} is then a_(i+2)=0, as claimed. At m=8 the literal invariance space on the even slice is zero, while the odd slice has the all-ones direction and needs six additional fixed reads.

This is a linear-observer theorem for cyclic tapes. It is not a lower bound for adaptive XOR protocols, an arithmetic statement about a marked isogeny, or a theorem about the isolated-seed center.
