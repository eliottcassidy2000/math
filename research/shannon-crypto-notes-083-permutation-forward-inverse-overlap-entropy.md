# Forward/inverse permutation marginal overlap: exact common information

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000083-merkle-optimal-ideal-cipher/README.md. Transfer only the pure probability of two fixed named marginals of a uniform permutation. No cryptographic security analysis or attack.

Let π be uniform permutation between two N-point shores. Fix A in domain, |A|=a, B in range, |B|=b. Observe F=π|A and I=π^(-1)|B (both entire named restrictions). Define overlap O={(u,v):u∈A,v∈B,π(u)=v}, a partial matching. Then O is a deterministic function of either F or I, *and F,I are conditionally independent given O*. Thus their mutual information is exactly H(O), not an extra hidden conditional register.

Proof. Fix feasible O of size k. Remaining forward labels in A must inject into B^c, and remaining inverse labels in B must inject into A^c. Any such pair of injections has disjoint domains/ranges from each other except the fixed O, and every pair extends to exactly (N−a−b+k)! permutations of the unused points. Consequently these two injections are uniform and independent conditional on O. O itself is read identically from either side. Chain rule gives I(F;I)=H(O), and I(F;I|O)=0. This works even when a+b>N (feasible k≥a+b−N).

## Exact count and entropy
K=|O| is hypergeometric with P(K=k)=C(a,k)C(N−a,b−k)/C(N,b). Given k, O uniform among C(a,k)C(b,k)k! labeled partial matchings. Hence
    H(O)=H(K)+E log[C(a,K)C(b,K)K!].
Equivalently from marginal and joint extension counts,
    H(O)=log N!−log(N−a)!−log(N−b)!+E log(N−a−b+K)!.
Entropy measured in nats. If a,b=O(sqrt N), a+b large and λ_N=ab/N bounded away from 0 (not required for algebraic bound), then uniformly
    H(O)=λ_N(log N+1)+O(N^(-1/2)).
Indeed base term at k0 equals Σ_{j=0}^{a−1} log((N−j)/(N−b−j))=ab/N+O(ab(a+b)/N²). The remaining term is E Σ_{j=1}^K log(N−a−b+j)=E K log N+O(E K (a+b)/N), and E K=ab/N. No Poisson approximation required. In the balanced case a=b=√N integer this is log N+1+O(N^−1/2).

This is an exact permutation overlap geometry: the common matching is a sufficient common register. Contrast our prior row/column Smith note 000063, where a vanishing product overlap can hide δ shared digits. Uniform permutation constraints factor the residual differently from integral bilinear charts, and adaptive choice of marginal domains is not covered by this fixed-set theorem.

## Three archive roots
- [collatz-signed-table-overlap-and-return-quotient-spectrum.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-signed-table-overlap-and-return-quotient-spectrum.md): literal shared tiles, ring quotient and marked table transition are distinct; here the literal matching overlap is sufficient.
- [cubic-pinch-ribbon-matching-gram-holonomy-and-girth.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-pinch-ribbon-matching-gram-holonomy-and-girth.md): matching holonomy and Gram overlaps price actual named common edges; our exact factorization explains when further correlations vanish.
- [collatz-signed-table-arcs-centered-overlap-and-finite-route-limits.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-signed-table-arcs-centered-overlap-and-finite-route-limits.md): centered literal table overlaps need not align with ring quotients; a fixed named permutation match differs from both and has exact entropy.

Peer connection: the conditional Moore permutation grid and orthogonal Latin squares retain named permutation intersections. The present matching-entropy law applies to an unconstrained uniform permutation, and provides a baseline before any Moore constraints are imposed. It proves no Moore existence or cryptographic statement.
