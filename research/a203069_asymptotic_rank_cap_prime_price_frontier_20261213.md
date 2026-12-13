# Exact asymptotic prime-price frontier under a rank cap

This builds on the [fixed-XOR prime-price formula and maximal-coverage rigidity](https://github.com/eliottcassidy2000/math/commit/91737ce28cf1f0f4bfff366ce0093fe37fdc6888), using the same dyadic board and restricted A203069 indexing. Let the rank of the linear kernel be **at most r**. Write alpha for a required limiting fraction of actual successor edges captured, and first count **distinct prime sum values separately for each odd XOR difference**, then add over differences and normalize by q/log q. This is not the number of repair pairs; their exact frontier is given below.

For every finite index set I={i_1<...<i_k} of size k<=r put

    A(I)=sum_j 2^(-i_j),
    P(I)=2^(1-i_1) * product_(j=2)^k (1+2^(-(i_j-i_(j-1)))).

Both quantities are zero for I empty. The least asymptotic price to capture limiting fraction at least alpha is exactly the minimum of P(I) over these sets with A(I)>=alpha; if alpha>1-2^(-r) the target is infeasible. In particular the exact efficient frontier reduces to finite subsets of the marked carry-chain indices, rather than arbitrary subspaces of growing boards.

## Attainment and the jump-to-gap product

Use the fixed span V of the prefix words d_i=2^i-1 for i in I. They are triangularly independent, so the rank is k. They capture no additional prefix: the set of all prefix words is independent even with the missing prefix included. Replacing each generator after the first by d_(i_j) XOR d_(i_(j-1)) gives disjoint bit blocks of lengths i_1,i_2-i_1,... . An odd element must contain the first block and chooses any subset of the others. Shannon's fixed-mask PNT coefficient 2 sum_(odd d) 2^(-wt(d)) therefore factors as P(I). Its capture fraction is A(I).

## Lower bound against moving kernels

For any sequence of kernels with rank at most r, pass to a subsequence approaching its lower limiting normalized price and then diagonalize membership of each fixed prefix word. The resulting stable index set I has size at most r by independence, and every fixed finite set of its generators is in the kernel eventually on this subsequence. The successor fraction along this subsequence tends to A(I): fixed carry words have their limiting densities, the total tail of all larger carry-word densities tends to zero, and the non-identity adjacencies of A203069 are negligible as established in the cited note. Every odd d in the fixed span of I independently contributes its fixed PNT coefficient, so the price is at least P(I).

A minimizing I exists whenever alpha is feasible. For a minimizing sequence of such sets diagonalize the indices; those escaping to infinity contribute no coverage, and can only reduce the product price when dropped. Thus the limiting fixed subset is feasible and costs at most the infimum. This proof uses no uniform PNT at moving bit positions.

At rank at most two the price of every attainable carry profile is exactly twice coverage. At rank at most three a profile with three indices pays one additional odd comparison word. If the gaps after i_1 are j and l, and a=2^(-i_1), b=2^(-j), c=2^(-l), its extra price above 2A is exactly 2ac. This is the structural origin of the price of a third captured carry. For this distinct-sum convention, the same limiting frontier holds at **exact rank r**. As in [Ramanujan's exact-rank construction](https://github.com/eliottcassidy2000/math/commit/63a58cb0fa5504bb893bdd2da3e176a144275af6), put extra dimensions on disjoint high blocks of L bits, separated from the old support. In the fixed-block-width limit every added odd mask costs at most 2^(1−L), and no new prefix is added. Let L grow slowly by a diagonal limit. This construction does not give vanishing cost for repair pairs.

## If the price is paid per repair pair

A difference with w set bits realizes each distinct sum on exactly 2^(w−1) unordered pairs ([Riemann's multiplicity correction](https://github.com/eliottcassidy2000/math/commit/6075677e1bebcb36852cd5faf30ef8563364c55e)). Thus the normalized price of **each fixed odd difference is one**, regardless of its weight. A k-prefix span has 2^(k−1) odd differences for k>0, so the exact rank-cap price for coverage at least alpha>0 is simply 2^(k−1), where k is the least integer with alpha<=1−2^(-k), and this is feasible iff k<=r. Pick the first k prefixes for attainment; for the lower bound any stable subset achieving alpha needs at least k indices, and its fixed odd span alone pays this much. At coverage zero the rank-cap optimum is zero. For example the 7/8 target costs four per q/log q, not 9/4. Exact rank r with k<r need not follow from this rank-cap proof for the per-pair objective.
