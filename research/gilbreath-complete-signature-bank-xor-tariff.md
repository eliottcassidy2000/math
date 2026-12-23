# Exact pair-XOR tariffs for a complete binary signature bank

The [component parity theorem](https://github.com/eliottcassidy2000/math/commit/591190bcf138243197d80a2b3b478a8665b9ef03) reduces pair queries to partitioning signatures into zero-XOR blocks. If each nonzero vector of F₂^d occurs once, for every d>=2 the exact cost is

    (2^d−1) − floor((2^d−1)/3).

The lower bound holds because no block can have size one or two. For even d identify the space with F₄^(d/2); each one-dimensional F₄ subspace supplies a disjoint triple of nonzero vectors with zero sum. This attains the bound.

For odd d>=3 write V=U⊕W with U=F₂³ and W even dimensional. On the nonzero U shore use one Fano line and its four-vector complement. The complement has zero sum because the sum of all seven nonzero vectors is zero. On W{0} use the preceding F₄ line partition. For any such triple (w₁,w₂,w₃), take all eight triples

    (x,w₁), (T x,w₂), ((I+T)x,w₃),    x∈U,

where T on U is multiplication by any element of F₈ outside {0,1} under an identification U≃F₈. Both T and I+T are invertible. Each triple sums to zero and they use each vector above the three quotient points exactly once. Hence the only non-triple block is the one four-element block on U. The partition has floor((2^d−1)/3) blocks and is optimal. The tariffs in dimensions 3,4,5,6,7 are respectively 5,10,21,42,85. This is a resource theorem for any component register that actually has the full signature bank, not a claim that a given set of Gilbreath outputs supplies that bank at every dimension.

Archive links: [the three-strand Pascal/Baer comparison](https://github.com/eliottcassidy2000/math/commit/213abb58b3d710bbc6766e0fc6f3518c33cc74aa) motivates a quotient and a lift over each small projective piece; [the exact phase return clock](https://github.com/eliottcassidy2000/math/commit/4d15f00c7c8c4655d002ddc364b6aca8e6d4d6ed) separates the named quotient from the internal register; [the signed carry index](https://github.com/eliottcassidy2000/math/commit/586f7c3af9f9f424e9d821037cbd104605f7032c) distinguishes rank or number of values from physical resolution cost.
