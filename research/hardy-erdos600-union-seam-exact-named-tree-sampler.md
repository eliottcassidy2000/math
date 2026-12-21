# An exact named-edge sampler for the union retirement core

[Neményi's contraction](https://github.com/eliottcassidy2000/math/blob/c38392ab94c608e76802accc9e7ff865eeaf2347/research/nemenyi-retirement-tree-named-seam-and-electrical-contraction.md) replaces the two punctured cubes by boundary cliques and gives an exact sampler for the XOR core. Here is the union-core counterpart: the entire law of named origin and matching edges is a positive mixture of independent local draws with **two independent uniform special names**. The special names may coincide, with probability exactly 1/a, where a is the active dimension. This was derived independently of [Heraclitus’s simultaneous finite sampler](https://github.com/eliottcassidy2000/math/blob/afe45075ba355ed7fdb93b7bd351f79ee16af7c8/research/heraclitus-retirement-union-tree-exact-named-sampler.md); the exact collision formula below refines [his asymptotic named law](https://github.com/eliottcassidy2000/math/blob/e7a3dec6f59635d64988292bc46ee26488eec887/research/heraclitus-retirement-spanning-trees-named-seam-point-process.md). It is about the sparse retirement core, not unrestricted Erdős #600.

## The sampler

Write x_i,y_i,z_i for the two origin edges and the across-shore matching edge at label i. Put κ=(a−1)/(1−2^(1−a))−1 and suppress i in the following local polynomials. Each multiaffine polynomial with nonnegative coefficients specifies a random set of edges by sampling a monomial with weight proportional to its coefficient:
    
    T = xy+xz+yz
    D = κ²+κ(x+y+2z)+T
    N_x = κx+T,   N_y = κy+T,   N_z = κz.

Draw I,J independently uniformly from [a].

- If I=J, sample that name by T.
- If I≠J, choose a type pair (x,y), (x,z), (y,z) with probabilities proportional to (κ+3)², κ(κ+3), κ(κ+3), respectively. For type (u,v), draw name I by N_u and name J by N_v.
- Independently draw every other name by D.

The special names are latent, not necessarily recoverable from an observed tree. In particular N_x can produce yz, so the special carrier type is not a claim that x itself was compulsory. Setting selected edge variables to zero first gives the corresponding conditioned avoidance law: reweight the mixture by the local partition functions, then draw independently within each term.

## Determinant proof

The boundary contraction keeps the whole generating polynomial up to a constant, by the [Schur complement for network reduction](https://arxiv.org/abs/1102.2950) as applied in the pinned contraction. Each shore clique has Laplacian κ(I−J/a). Ground the shared origin, order the remaining vertices in pairs by name, and let L_i be the two-by-two grounded Laplacian of the local triangle. Its diagonal entries are x_i+z_i,y_i+z_i; its off-diagonal entries are −z_i. The grounded global Laplacian is block diagonal with blocks K_i=κI+L_i, minus the rank-two matrix for the two constant shore vectors. The matrix determinant lemma gives
    
    det L_ground = (∏_i D_i)/a² · det(∑_i (I−κ K_i⁻¹)).

The two-by-two matrix I−κ K_i⁻¹ is a grounded triangle Laplacian of edge weights N_(x,i)/D_i,N_(y,i)/D_i,N_(z,i)/D_i. Its determinant is T_i/D_i; this follows directly from determinant multiplicativity since I−κ K_i⁻¹=L_i K_i⁻¹. Thus expansion after aggregation gives:
    
    a² det L_ground
       = ∑_i T_i ∏_(k≠i) D_k
         + ∑_(i≠j) [ N_(x,i)N_(y,j)+N_(x,i)N_(z,j)+N_(y,i)N_(z,j) ]
             ∏_(k≠i,j) D_k.

All terms are positive polynomials. At unit weights D_0=(κ+1)(κ+3). The total coefficient weight in the bracket for any fixed ordered distinct pair of names is 3D_0. The weight for a coincident pair's local T is 3. After multiplying by the other D factors, both kinds of ordered pairs have exactly the same total weight 3D_0^(a−1). This proves the uniform independent choice of I,J and the conditional local rules. The denominator a² cancels upon normalization. Zero-weight specializations follow by polynomial identity. An exact fraction-free determinant replay on 324 nonuniform nonnegative edge assignments in dimensions 2 through 7 confirmed the identity.

## Exact collision formula

The probability that **no name carries two or more selected edges** is
     
    (1−1/a) · (κ²/D_0) · (1−3/D_0)^(a−2).

Indeed coincident special names force two edges. For distinct special names, multiplying each pair-type weight by its two singleton probabilities gives three equal products κ². Summing and dividing by 3D_0 yields κ²/D_0. Every ordinary name avoids a double mark with probability 1−3/D_0. Since κ=a−2+o(1), its complement is 8/a+O(a^−2), recovering Heraclitus's first-order collision constant and now giving the exact finite expression. This boundary reduction preserves named edge events, not the individual interior paths.
