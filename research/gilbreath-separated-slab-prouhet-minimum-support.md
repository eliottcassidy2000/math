# Two separated slabs realize exactly twice the minimum Prouhet support

For r≥0 let s_r be the smallest support size of a nonzero integer-exponent stencil with coefficients 0,±1 whose order at W=1 is at least r. For r≥1 this is the distinct-entry Prouhet–Tarry–Escott minimum at equal powers through r−1. The theorem distinguishes order at least r from order exactly r.

**Theorem.** If an order-exactly-r stencil G attains s_r, then there are two finite separated slabs, on the same start board, for which a correction at grade r+1 costs exactly 2s_r together, but either slab alone requires linearly many flips in its width. The single-slab targets are feasible. In particular the optima at grades 1, 2, 3, 4 are 2, 4, 8, 12.

### Construction

Normalize G to support [0,B]; negate it if necessary to get positive grade-r coefficient c. Write k=r+1. Put P_t(W)=∏_{j=0}^{k−1}(W^(c·2^j·t)−1) and put F_t(W)=∑_{i=0}^{t−1} W^(B+1+i)P_t(W). The 2^k t sites are distinct because the subset sums are different multiples of c·t and all translations i have distinct residues. They fit in [B+1,L] with L=B+(c(2^k−1)+1)t. Its first k coordinates are zero and its grade-k coefficient M is c^k 2^(k(k−1)/2)t^(k+1).

Take D=M/c; the slabs are [0,L], [D,D+L]. The joint witness (W^D−1)G has target grade k equal to M, exactly 2s_r positions, and all lower moments zero. F_t and W^D F_t are compatible with that witness on one start board, since they avoid the two local intervals through B.

### Lower bound

A one-slab witness uses at least 2^(2k−1) k! M/L^k flips by testing T_k(2x/L−1); translation to local coordinates changes neither the vanishing lower moments nor the grade-k target. This is linear in t for each fixed G, so for sufficiently large t it exceeds 2s_r.

Otherwise assume a witness has fewer than 2s_r sites and uses both slabs. For local signed power moments U_i,V_i, total degree-j vanishing gives
    0 = U_j + V_j + ∑_{i=0}^{j−1} binom(j,i) D^(j−i) V_i .
Induct on j=1,…,k−1. Once V_i=0 for i<j−1, only jD·V_(j−1) remains in the sum. For sufficiently large t, |U_j+V_j|<2s_r L^j<D, so the integer V_(j−1) must be zero. The preceding equation then gives U_(j−1)=0 (or use the zeroth equation when j=1). Each participating slab therefore has order at least k−1=r, and needs ≥s_r sites. For k=1, there is no induction and a nonempty slab needs ≥1 site.

### First four levels

For r≥1 a distinct-entry stencil of order at least r has at least r positive and r negative sites: otherwise Newton's identities for the power sums through r−1 would force identical sets. For r=1,2 this lower bound is attained by W−1 and (W−1)(W²−1), respectively. For r=3, the disjoint triples {0,4,5} and {1,2,6} share sum 9 and square sum 41, but their cube sums are 189 and 225. Thus s_3=6 with leading binomial moment 6 after choosing the positive sign. The two-slab grade-four optimum is therefore exactly 12 in the displayed family. This is an optimum in flip cost for a feasible designed target, not a bound on the maximum degree-four aperture at fixed width or on the actual frozen decic vector.

[Explicit cubic construction and replay](https://github.com/eliottcassidy2000/math/blob/a7f8d94a679eb49943a77057eb3afa2eb95e1215/research/gilbreath-joint-slab-exact-cubic-jet-saving.md).
