# Joint affine-port laws on a shared hidden line: the extra datum is a triangle charge

[The exact nonsplit two-port convolution](https://github.com/eliottcassidy2000/math/blob/5ab6d51a25be20d08c1d209b6e8bdabb5abe7a87/research/heraclitus_frieze_two_affine_ports_exact_nonsplit_convolution.md) compresses each bracket marginal to one shift and a precision cutoff, given the homogeneous histogram. Here is an exact joint rule in a different scoped setting: an isotropic kernel whose affine evaluations point along one common read. In this family *all* pair histograms can agree while joint support is disjoint. The missing data is the oriented simplex face charge, not another one-edge digit.

## Exact joint law, complete or sparse

Over R=Z/p^e, take any finite paired module with alternating form B and isotropic common kernel K, so B(K,K)=0. For m marked anchor cosets w_i+K, assume
```
B(w_i,x)=α_i λ(x)  (x∈K),       α_i∈R^×,
```
with the same R-linear λ:K→R and image I. The units are named marks. For independent uniform U_i=w_i+x_i, normalize each bracket by α_iα_j. Then
```
Y_ij = c_ij + u_j − u_i,
c_ij = B(w_i,w_j)/(α_iα_j),      u_i=λ(x_i)/α_i.
```
The u_i are independent uniform on I. Consequently one bracket is uniform on c_ij+I (before normalization apply the unit scaling). But the joint condition for prescribed targets y is that every y_ij−c_ij belongs to I and that its oriented sum around every cycle in the graph of prescribed comparisons vanishes. Indeed along a spanning forest each edge gives a unique potential difference, and each connected component has exactly |I| choices of starting potential. This gives **|K|^m / |I|^(m−c(G))** actual ordered completions when compatible, and zero otherwise; c(G) includes isolated vertices. In the complete graph it is enough to read triangles through one fixed root. It is the same cone recovery as the [tournament simplex face dictionary](https://github.com/eliottcassidy2000/math/blob/579b11bae1bb05669667e00e17db6bdc529687f0/research/mondrian-simplex-ternary-frieze-and-oriented-mc3.md), now on an affine completion space rather than a ±1 tournament.

Equivalently the full affine law, with α fixed, is specified exactly by the single-edge residues c_ij mod I and the oriented triangle sums of c as elements of R, not just mod I. Two representatives w_i in the same cosets affect c only by a potential gradient in I, so these are legitimate coset invariants. If any of these named marks differ, the corresponding joint supports are disjoint. A comparison forest has no such extra check and its bracket coordinates are jointly uniform on their edge cosets.

## Small actual symplectic counterexample at every precision

Use two standard symplectic planes, with B(e_i,f_i)=1 and no cross terms between planes. Fix b with 0≤b<e and K=p^b R e_1, so I=p^b R. The pairing is perfect and K can be obtained by prescribing the anchor readings from K⊥. Set all three representatives to f_1 in model A. In model B take
```
w_1=f_1,   w_2=f_1+p^b e_2,   w_3=f_1+f_2.
```
In both models the common λ maps x e_1 to −x, and all α_i=1. Every pair's bracket is uniform on p^b R in both models, since the only new shift is c_23=p^b. But the three directed brackets around 1→2→3→1 always sum to 0 in A and to p^b in B. In particular all-zero targets have |I| completions in A and none in B. For a concrete nonsplit test take p=2,e=2,b=1: every one-edge bracket is equally likely 0 or 2, yet there are two all-zero triples versus zero.

A broader interpretation uses w_i=f_1+z_i with z_i in the residual symplectic planes. The root face charge is then exactly B(z_i−z_0,z_j−z_0), a Gram bracket of differences. Thus residual alternating rank limits the hidden charges even when the individual marginal laws coincide. This does not classify arbitrary non-isotropic kernels, prove a three-port rule from marginal histograms alone, or construct a physical Mondrian seam.
