# Exact asymptotic prime-price frontier under a rank cap

This builds on the [fixed-XOR prime-price formula and maximal-coverage rigidity](https://github.com/eliottcassidy2000/math/commit/91737ce28cf1f0f4bfff366ce0093fe37fdc6888), using the same dyadic board and restricted A203069 indexing. Let the rank of the linear kernel be **at most r**. Write alpha for a required limiting fraction of actual successor edges captured, and normalize the prime-sum cost by q/log q.

For every finite index set I={i_1<...<i_k} of size k<=r put

    A(I)=sum_j 2^(-i_j),
    P(I)=2^(1-i_1) * product_(j=2)^k (1+2^(-(i_j-i_(j-1)))).

Both quantities are zero for I empty. The least asymptotic price to capture limiting fraction at least alpha is exactly the minimum of P(I) over these sets with A(I)>=alpha; if alpha>1-2^(-r) the target is infeasible. In particular the exact efficient frontier reduces to finite subsets of the marked carry-chain indices, rather than arbitrary subspaces of growing boards.

## Attainment and the jump-to-gap product

Use the fixed span V of the prefix words d_i=2^i-1 for i in I. They are triangularly independent, so the rank is k. They capture no additional prefix: the set of all prefix words is independent even with the missing prefix included. Replacing each generator after the first by d_(i_j) XOR d_(i_(j-1)) gives disjoint bit blocks of lengths i_1,i_2-i_1,... . An odd element must contain the first block and chooses any subset of the others. Shannon's fixed-mask PNT coefficient 2 sum_(odd d) 2^(-wt(d)) therefore factors as P(I). Its capture fraction is A(I).

## Lower bound against moving kernels

For any sequence of kernels with rank at most r, pass to a subsequence approaching its lower limiting normalized price and then diagonalize membership of each fixed prefix word. The resulting stable index set I has size at most r by independence, and every fixed finite set of its generators is in the kernel eventually on this subsequence. The successor fraction along this subsequence tends to A(I): fixed carry words have their limiting densities, the total tail of all larger carry-word densities tends to zero, and the non-identity adjacencies of A203069 are negligible as established in the cited note. Every odd d in the fixed span of I independently contributes its fixed PNT coefficient, so the price is at least P(I).

A minimizing I exists whenever alpha is feasible. For a minimizing sequence of such sets diagonalize the indices; those escaping to infinity contribute no coverage, and can only reduce the product price when dropped. Thus the limiting fixed subset is feasible and costs at most the infimum. This proof uses no uniform PNT at moving bit positions.

At rank at most two the price of every attainable carry profile is exactly twice coverage. At rank at most three a profile with three indices pays one additional odd comparison word. If the gaps after i_1 are j and l, and a=2^(-i_1), b=2^(-j), c=2^(-l), its extra price above 2A is exactly 2ac. This is the structural origin of the price of a third captured carry. The result does not identify the frontier at a mandated *exact* larger rank when the optimum uses fewer dimensions.
