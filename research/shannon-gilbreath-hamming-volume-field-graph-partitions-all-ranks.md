# Fano-book gluing by field-graph partitions: every rank r≥5 attains demand 2^(r−3)

[Littlewood's spread repair](https://github.com/eliottcassidy2000/math/blob/773d5cc7a68e73eeb7e20e5adf83b71048c06e7f/research/littlewood-gilbreath-hamming-multicover-spread-repair.md) gives demand 2^(r−3) when 3 divides r. [Hadamard's common-line Fano book](https://github.com/eliottcassidy2000/math/blob/8a40f8fed4c0be3da8dd5523edb8c980d51ef42b/research/hadamard-gilbreath-hamming-common-line-fourfold-rank-five-repair.md) attains it for every odd r. Here a disjoint **mixed-dimensional field-graph partition** fills the even ranks: every r≥5 has a volume-perfect physical Hamming-star bank at demand λ=2^(r−3). In particular rank 8 attains 32 rather than the 64 supplied by a 2-spread. This is an upper construction, not a minimality theorem at rank≥6. Rank 4 remains exceptional at minimum 4.

## Lifting a local perfect packet through a vector space partition

Recall the exact Fourier equality equations. For each nonzero label z, a nonnegative integer measure h_z on linear functionals b with b(z)=1 must have mass λ, and for distinct z,y the total weights evaluating to 1 on the other's label satisfy c_z(y)+c_y(z)=λ.

Suppose the nonzero vectors of an r-space V are partitioned into nonzero parts of subspaces K of varying dimensions s. Suppose inside each K we have a perfect packet of demand λ_s=2^(s−3). Given a label z∈K, extend each local functional b to every functional on V restricting to b on K, with the original multiplicity h_z^K(b) on each extension. There are 2^(r−s) extensions, so the resulting mass is uniformly 2^(r−3). For y∈K the incidence sums are multiplied by this same factor and hence satisfy the equality. If y lies in another block, each extension fiber evaluates y evenly in {0,1}; the two counts are λ/2. Thus the global Fourier conditions hold exactly, including all cross-block comparisons.

## The field-graph partition for even rank

For even r≥6 write V=U⊕W, dim U=3, dim W=r−3 odd and at least 3. Identify W with F_(2^(r−3)) and choose any fixed injective F2-linear map ι:U→W. For each α∈W the graph
```
K_α={(u,α ι(u)):u∈U}
```
is a 3-dimensional subspace. Graphs for distinct α intersect only at zero, since multiplication by their field difference is injective. Moreover every (u,w) with u≠0 is in exactly one graph, α=w/ι(u). Add the subspace {0}⊕W. This partitions V\{0} into 2^(r−3) Fano spaces and one odd-dimensional book. Each Fano space has the rank-three demand-one assignment; W has Hadamard's odd-rank demand 2^(dim W−3). Applying the lifting lemma gives the promised all-rank demand.

The construction has genuine asymmetric charts: the single large W is distinguished even when the corresponding field multiplication symmetries of the 3-spaces are regular. At r=6 it is simply a 3-spread, while r=8 is 32 three-spaces and one five-space with its common-line book. It is not necessary to partition all labels into equal-sized blocks.

Physical multiplicity is respected. Each lifted h_z(b) is at most the local packet mass, hence at most λ. An odd halfspace pattern has a reference word differing in H−1 named positions there, H=2^(r−1), as in Hadamard's proof. Varying that reference chart gives at least H−1 distinct physical realizations of the same marked subcube, greater than λ=H/4. Codeword center obligations likewise have sufficient distinct inventory. Thus the equality is physically admissible in the formal phase-bank model.

## Why the obvious common-plane book does not give the same improvement

There is an exact obstruction to merely replacing Hadamard's shared line by a shared two-dimensional subspace A and taking every 3-space through it. If the ordinary rows in each page use single deterministic local functionals extended uniformly, then for a shared label z∈A\{0} the cross conditions force its functional evaluations on every ordinary label v to be deterministic. Since these v span V, each shared row is concentrated on a single global functional b_z.

For any v∉A the three shared labels z_1,z_2,z_3=z_1+z_2 give the requirements b_v(z_i)=1−b_(z_i)(v). Summing over the three in F2 implies (b_(z_1)+b_(z_2)+b_(z_3))(v)=1. This asks a linear functional to equal one on every vector outside A. When dim(V/A)≥2, choose two such vectors in distinct nonzero quotient classes; their sum is also outside A, contradicting linearity. The three shared rows cannot simultaneously glue using deterministic page assignments. This is a restricted book obstruction; the disjoint mixed-dimensional partition above avoids it rather than asserting that all possible common-plane schemes fail.

Archive lenses: [S203/S209 full versus fixed Hamilton-path tilings and CUT⊕CYCLE decomposition](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df) suggests allowing heterogeneous component dimensions; [March 24-cell/permutohedron/D4 triality](https://github.com/eliottcassidy2000/math/commit/206f582e4573991d52b9715dc11f008d4309837e) suggests separating a globally distinguished higher-dimensional component from equal local shells; [November Thomassen merge r+k=n+1 dichotomy](https://github.com/eliottcassidy2000/math/commit/aaaf77d896967068bfbb95c2f329c02c2dfe9c82) suggests building larger carriers by gluing an existing local classification rather than enforcing an unnecessarily homogeneous decomposition.

Local phase-bank geometry only; no actual consecutive-prime realization or all-order optimal-demand assertion is made.
