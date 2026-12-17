# The four-site return entropy improves the universal no-zero lift

Fix an odd wheel modulus Q and the [positive four-address lift](https://github.com/eliottcassidy2000/math/blob/66b82b2cc98e3feba270e84fb2a29b408d6fe021/research/weil-gilbreath-minimal-branching-wheel-carrier.md). The [universal perturbation construction](https://github.com/eliottcassidy2000/math/blob/e568dc56414b44c7412b7ecaf2ce3777b5791355/research/gilbreath-universal-periodic-lift-exponential-gap.md) bounds the gap inflation by O(Q² R 4^R) while preserving the marked second-difference signs. Counting the actual local language gives an improved bound
```
O(Q² (R+1) 2^(5R/4)).
```
The correction is one period of R+1 marks chosen **before** the tape; all cells through depth R are nonzero, and the resulting tape keeps its wheel residues and its marked second-difference signs. If every previously nonzero sign through depth R must be preserved instead, the same bank of marks can be chosen at gap bound O(Q² (R+1) 2^(9R/4)) by increasing the rigid scaling factor. Neither bound claims optimality.

## Count the physical profiles, not every sign word

A decision state A or B fixes the physical half-gap at a handoff. One sign choice fixes all four steps until the next decision. The four tiles have two possible start states and two choices each; any local start can be specified by its tile and its offset 0,1,2,3 in that tile. Once that tile is specified, subsequent handoffs double the number of possible extensions only every four steps. In a dependency window of r+1 prime sites, the r consecutive half-gaps involve r−1 sign moves. Hence there are at most
```
16 · 2^(ceil(r/4)+1)
```
possible translated windows, an upper bound also valid for partial terminal tiles. The concrete integer lift, not just the modular path, is counted: the two handoff gaps are fixed, and the signed moves have predetermined amplitudes alternating 1 and 1+Q, reset after each even-length tile. The constant gap bound of the base lift is O(Q).

## One mark bank for all windows

Set L=R+1. Pick independent marks C_j from {0,...,B−1}, j mod L, with B a sufficiently large absolute constant times L 2^(5R/4). For any fixed K of the form specified below, transform every original site P_i to K P_i+2Q C_(i mod L). At a given dependency window, freeze every mark except its last one. It occurs exactly once in the window. The depth-r cell, treated as a function of that unexposed site, applies r successive maps x↦|x−a|; the quantities a are already fixed by earlier sites. The last map requires a single input to give zero, and each predecessor gives at most two preimages. Thus the bad-mark probability is at most 2^(r−1)/B. Summing over the L phases, profile counts and r=1,...,R gives
```
O((L/B) ∑_(r≤R) 2^(5r/4)) <1
```
with the chosen constant. One bank therefore works for all tapes and all positions. This counts even those windows that were identically zero at some depths in the unperturbed model.

For the first version choose the smallest odd K≡1 mod Q above 4QB. A gap perturbation is bounded by 2Q(B−1), a signed second difference perturbation by 4Q(B−1). Integer gaps and nonzero signed second differences in the base are therefore preserved in sign, and all residues mod Q and all prime-site parities are preserved. For the stronger version instead take the smallest such K above 2Q·2^R B. Under perturbation the sup norm of the error in an absolute-difference row at depth j grows by at most 2 per layer, by the triangle inequality. Before the last absolute value the same bound holds for the signed subtraction. Consequently a nonzero original signed value at depth j≤R retains its sign. In either version the mark existence proof is independent of the chosen K; no circular choice of K and marks is involved.

This improves the count-based method by using the exact handoff entropy; it is separate from the [staggered valuation registers](https://github.com/eliottcassidy2000/math/blob/4cd4cdcb59bea3101e326702fdab6cb0250b27a8/research/gilbreath-periodic-lift-two-cuts-exponential.md), which are deterministic and work for arbitrary tapes with integer endpoints. The [archive's fixed-fiber tape distinction](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/05-knowledge/results/periodicity_universality.out) motivates preserving the physical local profile rather than treating all formal outputs as independent; the key input here is literally the four-step handoff table. The [unconditional prime-subsequence transfer](https://github.com/eliottcassidy2000/math/blob/d09308e2e4c28289c798543c25c10d53e57149af/research/gilbreath-exact-prime-subsequence-lift-of-difference-triangles.md) can realize marked difference data without consecutiveness. No bound here settles positive runs of actual consecutive primes or the Gilbreath leading column.
