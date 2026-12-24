# Exact prefix-excess obstruction for joint growing parity windows

The [shared-source entropy bound](https://github.com/eliottcassidy2000/each-problem/commit/17e60bf88fe970a56aca4176b25409ff784bd87a) uses the last source bit needed across every retained row. There is a sharper causal budget at **every earlier source cut**, and two useful exact independence/injectivity cases.

Retain an n-bit source prefix for integral 2-adic polynomial input rows Q_i, with w_i=v2(Q_i'(x))<n, as in the cited result. Each row's free parity tail is then a prefix-preserving bijective code of the same unread source W. Number its free bits starting at zero. Let I_i=[g_i,g_i+L_i) be the read interval for row i, B=Σ L_i, R=max(g_i+L_i). For t=0,...,R let B_t=Σ |I_i∩[0,t)|, and let U=|∪ I_i|. Define the causal overload
   D=max_(0≤t≤R)(B_t−t) ≥0.

**Exact bounds, all retained prefixes:** the joint support has size at most 2^(B−D); TV from the independent fair B-bit product is at least 1−2^(−D). All nonnegative-order Rényi entropies are between U and B−D (in bits). In particular:
* Pairwise disjoint windows give exact joint independence, for ANY admissible polynomial rows in this frozen chart, regardless of nonlinear phases.
* If the union of the windows covers [0,R), even without a single full-length row, the joint word recovers all R source bits exactly. Every Rényi entropy is R, and TV is exactly 1−2^(R−B).
* An early prefix overload cannot be repaired by later gaps. For example [0,3),[0,3),[6,7) has B=R=7 but D=3 and U=4; the joint entropy is exactly four, and TV=7/8, for all such row codes. The final-length budget alone detects nothing.

## Proof

The cited Taylor/parity lemma says each output bit at index j has the form W_j XOR h_(i,j)(W_0,...,W_(j−1)). The first B_t observed outputs depend only on t bits; at most 2^t possibilities occur, and even allowing arbitrary choices of the B−B_t remaining outputs yields the support cap 2^(t+B−B_t). Minimize over t. The uniform product measure of this support is at most 2^(-D).

Select one observed bit at each occupied source index. Reading these in increasing order gives fresh independent fair signs: conditional on all earlier source bits, the new bit has an independent fair W_j. Thus this selected subvector is uniform on 2^U possibilities. Every complete joint atom has probability at most 2^(-U), which proves the lower Rényi bound, including order infinity. If all windows are disjoint, the selected subvector is the whole word. If every index through R−1 is present, the triangular selected map can be inverted bit by bit and the whole joint word is a uniform injective image of W mod2^R. This also proves the stated exact TV values.

## Sharpness of the causal bound in the abstract triangular class

For arbitrary prefix-preserving bijections the upper entropy bound B−D is attained simultaneously for every Rényi order. At each occupied index j choose one row output W_j as a pivot. For each extra row at that index use W_j XOR W_e with a different earlier unobserved source index e if available, and duplicate W_j otherwise. At unoccupied indices add that source bit to the available list. All row maps extend to triangular bijections by setting unused outputs to W_j. The selected output matrix is linear over F₂. Its rank equals the number of pivots plus the number of earlier holes successfully matched, since pivot differences recover the chosen holes. Let d_t be the number of redundant outputs after processing indices <t. At each index the greedy matching yields d_t=max_(s≤t)(B_s−s)_+, by counting the currently unused source coordinates and permanently unmatched earlier outputs. The final rank is B−D. Its uniform image realizes equality in the support and TV bounds.

This sharpness construction is for triangular finite codes, **not** an assertion that arbitrary such codes arise from fixed integral 2-adic polynomials. The degree or coefficient divisibility needed to realize those row interactions is a separate task.

Archive lenses: [two-section rank-pencil source](https://github.com/eliottcassidy2000/math/blob/10f14831b966aacfe46248fcd66e9e2772cd2bb9/session201/rank-pencils/SOURCE-CONTEXT.md) separates multiple reads from actual independent source sections; [source-frame Jacobian divisor](https://github.com/eliottcassidy2000/math/blob/10f14831b966aacfe46248fcd66e9e2772cd2bb9/05-knowledge/results/source_frames_eit_20261011.md) motivates retaining invertible pivots; [source-refinement floor](https://github.com/eliottcassidy2000/math/blob/10f14831b966aacfe46248fcd66e9e2772cd2bb9/05-knowledge/results/collatz_source_refinement_floor_20261005.md) distinguishes a named source from its cylinder. This is exact finite information algebra, not a statement about ordinary Collatz convergence.
