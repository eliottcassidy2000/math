# Affine seed compression: common observer span instead of full histogram

Source [000119](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000119-low-degree-dealers-exponential-shares/README.md) motivates approximating a polynomial image distribution with a smaller affine domain. Here we isolate a pure finite sampling and moment-compression theorem, not an applied protocol.

Let F:F_q^n→Y be any map and P its uniform-input image distribution. Let V be a D-dimensional real linear subspace of mean-zero functions on Y with the L²(P) inner product (work modulo P-null functions). For m=q^k choose a uniformly random affine map L:F_q^k→F_q^n. Images L(s),L(t) for distinct seeds are independent uniform F_q^n: their difference uses a nonzero linear combination of independent uniform columns, and the independent offset makes either marginal uniform independent of that difference. Thus the sample indexed by all m seeds is pairwise independent even if L is not injective.

Let P_L be the law of F(L(s)) with uniform seed. For orthonormal basis f_i of V, the biases b_i=E_{P_L} f_i have expectation zero and variance exactly 1/m by pairwise independence.
Hence E_L Σ b_i²=D/m, and some affine choice satisfies
    sup_{f∈V, ||f||_(L²(P))≤1} |E_(P_L)f−E_P f| ≤ sqrt(D/m).
This is exact simultaneous control of the whole observer span, not a separate union bound for each view. If original F is polynomial degree≤d on its field-valued outputs, F∘L has degree≤d because affine substitution does not increase degree. The result does not bound n by the number of all possible outputs; it depends only on the intended observer dimension.

## All low-order marginals of a uniform binary cube
If P is uniform on {0,1}^B and V is the span of nonconstant Walsh characters of order≤h, then D=Σ_{j=1}^h binom(B,j). For every coordinate subset of size≤h, Parseval bounds TV of its compressed marginal from uniform by half the square root of the sum of its nonconstant squared Walsh biases, hence by ½sqrt(D/m) simultaneously for all subsets. In particular k seed bits suffice when q=2 and 2^k≥D/(4ε²); the original full-image size 2^B is not needed. For an arbitrary downward-closed marginal family, replace D by the number of its nonempty supports; higher alphabet sizes use independent coordinate contrast spaces and multiply their (q_i−1) dimensions.

## Universal lower counterpart for approximate low-order moments
Conversely let any distribution on the binary B-cube be supported on at most m words, with |E χ_S|≤δ for all nonempty supports |S|≤h. Set T=Σ_{j=0}^{floor(h/2)} binom(B,j). The Gram matrix of the T characters of order≤floor(h/2) has diagonal one and off-diagonal absolute value≤δ because the product of two different ones is supported on their nonempty symmetric difference of size≤h. Its rank is ≤m, and PSD implies trace²≤rank·Frobenius-norm². Therefore
    m ≥ T/[1+(T−1)δ²].
At δ=0 this recovers the exact orthogonality lower bound, and for δ≪1/sqrt T it retains essentially the same support price. The upper and lower statements use different moment sets and do not claim matching general seed length. They explain what portion of the large histogram must actually survive when only low-order relations are requested. In the uniform-cube model the independence of the original output is part of the hypothesis.

## Archive and peer bridge
- [crt-collision-types-and-four-flip-reset-histogram.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-collision-types-and-four-flip-reset-histogram.md)
- [binary-sign-kernel-common-frame-rank.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-sign-kernel-common-frame-rank.md)
- [bsd-rank-functional-support-and-rationality-boundary.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-rank-functional-support-and-rationality-boundary.md)
CRT four-flip collision types retain the full typed histogram rather than separate root counts. The binary sign kernel identifies a common frame rank across coordinates. The BSD rank functional support note distinguishes rank of the mean from rank of a sample. Here the common observer span has exactly the count D of independent retained directions, while the Gram lower bound shows why a sample cannot forget mutually orthogonal low-order characters. Peer marked rank and arithmetic tensor geometry can use this as a lightweight compression lemma once the needed function space is identified; no substantive arithmetic assertion is proved by it.
