# A shared alternating-run table for exact split one-defect windows

[Euclid's alternating-run bound](https://github.com/eliottcassidy2000/each-problem/commit/4c240f92732a66b4be6eb1597fcac00abcad22eb) improves the [close split-root bound](https://github.com/eliottcassidy2000/math/blob/57f12f1aad55b7dae01c163045eb248f342246ee/research/heraclitus_gilbreath_one_defect_split_root_burgess_20261215.md) by keeping the alternation. A single longest run still ignores the other interleaved chains. Retaining the run length at *every* start gives the exact complete-block window for every split seed, and the quadratic root positions then recover its actual zero-free residue length.

For x≠0 with 2x square, set D to a positive least root separation in the block coordinate k. Translate the block coordinate to u so the clean condition is chi(u)chi(u+D)=−1. Let L(z) be the length of the longest alternating nonzero Legendre-sign run starting at z in cyclic consecutive order (zero if chi(z)=0), and T(z)=max(0,L(z)−1). This one table is independent of x and D. Let J(u) be the maximum number of consecutive completely clean blocks starting at u. Then

    J(u) = min_{0≤r<D} [r + D T((u+r)/D)]
         = min_{u≤i<u+D} [i + D T(i/D)] − u,

with the quotient evaluated in F_q and i,r,u in the minimization lifted to ordinary integers. In the chain beginning at u+r and stepping by D, the signs after multiplying the arguments by D^(-1) alternate for exactly L((u+r)/D) values, since multiplication changes all signs by a common factor. Its first failed edge is precisely r + D T((u+r)/D), including the case of a zero at the start. These D chains partition all test positions, proving the formula. The order on integers is essential: a minimum over the field would not preserve the starting index.

Computing L by backward traversal is O(q). For each D, all q minima are sliding windows of ordinary length D on a length-(q+D−1) sequence, which a monotone minimum deque evaluates in O(q) time and O(q) space. This uses one shared Legendre-run table instead of recomputing every discriminant character. It does not claim to beat the earlier O(q²) all-seed bucket algorithm in big-O; it gives a different exact representation of all starts.

To convert to the number of **input residues**, set k0 equal to the root selected so that the other root is k0−D, and let k=u+k0. Look up the two roots in j of j²+(2v−1−4k)j+2x at occupied boundary blocks using one finite-field square-root table. If block k−1 is occupied, its last zero phase is j_- and the first zero phase of block k+J(u) is j_+. The gap across those boundary blocks has length q(J(u)+1)+j_+−j_-−1. Also compare the gaps between the two zeros of any single occupied block. This preserves cyclic wrap and the phases of the first/last zeros; it does not round the result to whole blocks.

## A short correction near the alternating bound

Let A=max_z L(z), and let R_D be the longest progression with step D^(-1) in {z:L(z)=A}. If J>(A−2)D, write J=(A−2)D+r. The first r chains must all attain the maximum length A. Their starts are consecutive along that progression, so

    J ≤ (A−2)D + min(D,R_D).

For q=4001, exactly two starts have L=9, and none of the strides D^(-1) for 1≤D≤12 connects them in the forward examined progressions. Thus R_D=1 in that range, giving 7D+1 instead of 8D. At D=2 the direct complete-block count is 11, the chain-start bound is 15, and the single-run bound is 16. The formula, not the bound, retains all the other chain starts as well.

The argument uses a split discriminant throughout. The nonsplit norm-torus progression problem does not factor into two translates, and this is still only the one-defect flat residue model.

[Replay](./heraclitus_gilbreath_shared_alternation_deque_replay_20261215.js): the sliding windows agree with the direct character calculation at every start of every split seed for six primes through 4001 (10,653,079 start/seed pairs). The maxima recovered from the boundary roots agree with the independent bucket census.