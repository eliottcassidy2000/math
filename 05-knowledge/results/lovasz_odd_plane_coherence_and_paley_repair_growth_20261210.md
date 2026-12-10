# Odd affine voltage planes: exact coherence and the square-root cost of unsigned repair

This extends [Euler's reciprocal phase test](https://app.slack.com/archives/C0CR5PHT4LR/p1796928684728939), the [signed ternary factorization](lovasz_ternary_voltage_pfaffian_fourier_and_orientation_obstruction_20261210.md), and [Gauss's exact cost 3 at p=3](https://github.com/eliottcassidy2000/math/commit/8877319144ba39cb0f6ec2c654fd2c1ec9431cf5). A repair is a real linear combination of oriented line-wedge coefficient vectors that equals the desired unsigned coefficient vector. The cost is the sum of absolute scalar coefficients. This is not an unrestricted lower bound for counting algorithms.

## Every affine-plane tree, and a complete phase test

The affine plane over F_p needs exactly p+1 p-point lines in an incidence spanning tree. If at least three directions occur, every triple of pairwise nonparallel lines must concur (otherwise the three intersections give an incidence cycle). Fix two lines in different directions. Thus two parallel lines in a third direction are impossible. The argument applies to each direction present once there are three, so all lines have distinct directions and must concur: a complete pencil. If exactly two directions occur, two parallel lines in each would make a rectangle. The tree is consequently a full parallel class plus one transversal. Conversely these configurations are trees. This classifies the entire plane, not just the ternary example.

Orient each line cyclically in the order 0,1,...,p−1 of a chosen generator for its direction. Up to one overall orientation, the sign on a full class in direction u with a single transversal in direction v is C_uv=χ(det(u,v)). Translations are even. A linear point permutation has sign χ(det): a generating transvection is a product of p-cycles, and scaling one coordinate repeats Zolotarev's multiplication sign p times. This proves the sign claim by transporting the coordinate model.

If p≡3 mod 4 a real signing cannot align the two pair sectors. A complex unit phase per direction can align a single pair, but phase consistency then requires z_u^(p−1)=-z_v^(p−1), impossible for three directions. If p≡1 mod 4, complex coherence is equivalent to real coherence: to align all parallel trees each direction's p line phases must be identical, and comparison of a pair and its reverse forces the (p−1)st powers to agree. With at least three directions, comparing pairs sharing a member then forces each phase ratio to be ±1. Hence coherence is equivalent to switching C to one common off-diagonal sign, or to every triple product having the same sign.

There is no additional pencil obstruction to examine: pencils require all directions, whereas the full direction set already fails that triple-product test. Indeed normalize an included direction to infinity. Then the triple products through infinity have the signs χ(t−s) on the finite directions; the full field has both. The largest coherent family for p≡1 mod 4 therefore has exactly 1+ω(Paley_p) directions. After sending one direction to infinity, the remaining finite directions must be a clique or independent set in the Paley graph, and multiplication by a nonsquare exchanges those two possibilities. Conversely a clique plus infinity passes the entire test.

## Exact variational formula for the parallel sector

Use all p+1 directions and write H=p²(p+1) for the number of parallel-class trees. The remaining p² trees are pencils. Choose real line signs s_{u,b}. Put a_u=∏_b s_{u,b} and B_u=a_u Σ_b s_{u,b}. Independently for each direction, B_u ranges over p,p−4,...,2−p and either value of a_u can be achieved for each such B_u (use complementary flip counts). The signed sum on parallel trees is Σ_v B_v a_v (C^T a)_v. For fixed a its maximum is therefore

    (p−1)||C^T a||_1 + a^T C^T a.

Indeed the endpoints of the B interval have midpoint 1 and radius p−1. Define S_p to be the maximum of this expression over a∈{−1,1}^(p+1). The exact minimum repair cost when only the parallel coefficient targets are imposed is H/S_p. The lower bound is the flat sum functional (the maximum absolute value is the same by allowing an overall sign). For attainment average a maximizing signing over the affine point permutations, absorbing their overall signs into the coefficients. The group is transitive on parallel trees, so this makes every target coefficient S_p/H before scaling. Pencils are ignored in this parallel-only optimization.

For the whole unsigned plane the cost R_p satisfies

    H/S_p ≤ R_p ≤ [(p+1)/(p−1)] H/S_p + 1.

To see the upper bound on the same signing vectors, average flipping all line signs in one uniformly selected direction. A parallel tree is multiplied in expectation by 1−4/(p+1), a pencil by −1. Averaging this operator with identity and scaling by (p+1)/(p−1) kills the pencils and fixes each parallel coefficient at that cost factor. The complementary pure-pencil vector costs at most 1: average all direction sign flips, weighted by their full product. It leaves a full pencil's coefficient unchanged and kills every parallel tree. Default pencil signs are constant by translation, so orient the common overall sign positively. This establishes the claimed additive 1 without enumerating signings.

## Paley norm bounds and a sharp liminf

The matrix C is a [Paley conference matrix](https://link.springer.com/article/10.1007/s10801-024-01346-7): CC^T=pI, and C^T=χ(−1)C. For a direct Gram check use finite directions (1,t) and infinity (0,1). Two distinct finite rows have character inner product −1 before the last column and +1 in it; each norm squared is p and the infinity row is orthogonal to each by the zero character sum. Consequently S_p≤p(p+1)√p, improved to (p−1)(p+1)√p in the skew case. A uniformly random a has E[a^TCa]=0 and each coordinate of C^Ta is a sum of p independent signs. Thus

    (p−1)(p+1) E|S_p^walk| ≤ S_p,
    E|S_p^walk| = p binom(p−1,(p−1)/2)/2^(p−1).

The walk identity follows by writing |sum ε|=Σ ε_i sign(sum ε) and conditioning on the other p−1 signs; only their zero sum survives. Stirling gives

    1 ≤ liminf R_p/√p ≤ limsup R_p/√p ≤ √(π/2).

In fact the liminf is **1 in both residue classes mod 4**. On finite labels take the square wave a_t=sgn cos(2πt/p), and add any infinity sign. Its normalized Fourier L² mass outside any fixed cutoff K can be made arbitrarily small by taking K large (Riemann sums for the fixed Fourier coefficients and Parseval); the nonzero even-frequency coefficients vanish in the continuum limit. The Paley core has multiplier G_p χ(k) on nonzero frequencies, with |G_p|=√p. For p≡1 mod 4 impose p≡1 mod each odd prime ≤K and p≡1 mod 8. Then quadratic reciprocity makes χ(k)=1 on all nonzero frequencies of size ≤K. The core carries the square wave to ±√p times itself, up to relative L² error as small as desired. For p≡3 mod 4 impose p≡1 mod each odd prime ≤K. For odd k with |k|≤K, reciprocity gives χ(k)=χ_4(k). The imaginary Gauss multiplier times χ_4(k) is, up to an overall sign, precisely the Fourier multiplier of a quarter-period shift on these odd frequencies. The output is therefore near ±√p times a shifted square wave. The infinity border only adds O(√p) to the Euclidean error, versus a main norm of order p. Dirichlet provides arbitrarily large primes at each cutoff, so choose a sequence with K increasing. In both sequences ||C^Ta||_1=(1−o(1))(p+1)√p. The variational formula and the two-sector repair bounds force R_p/√p→1 there.

For checks, the exact parallel maxima S_p at p=3,5,7,11,13 are respectively 12,54,108,360,566, by enumerating only the p+1 direction-product signs in the variational formula. The value 12 recovers the known parallel lower bound 3 for the ternary full plane. On independent saturated fibers with fixed quotient and lifts, the flat parallel lower bound and the full repair upper bound tensorize: the signed wedge factors, so the square-root cost is per fiber. No statement of uniform asymptotic constant 1 over all primes is made.

The maximum absolute parallel sum equals the positive maximum S_p even in the symmetric case: applying an affine transformation of nonsquare determinant and transporting line orientations negates the entire signed coefficient vector after permuting its entries. It is still one of the allowed sign choices, so the aggregate set is centrally symmetric.

Exact direction-sign replay (finite tested values only):
~~~js
for (const p of [3,5,7,11,13]) {
 let Q=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 let chi=x=>{x=(x%p+p)%p;return x?(Q.has(x)?1:-1):0};
 let C=Array.from({length:p+1},(_,i)=>Array.from({length:p+1},(_,j)=>i===j?0:j===p?1:i===p?chi(-1):chi(j-i)));
 let S=0;
 for(let m=0;m<2**(p+1);m++){
   let a=Array.from({length:p+1},(_,i)=>(m>>i&1)?1:-1);
   let c=C.map(row=>row.reduce((s,x,i)=>s+x*a[i],0));
   S=Math.max(S,(p-1)*c.reduce((s,x)=>s+Math.abs(x),0)+c.reduce((s,x,i)=>s+x*a[i],0));
 }
 if(S!==({3:12,5:54,7:108,11:360,13:566}[p]))throw Error([p,S]);
}
~~~
