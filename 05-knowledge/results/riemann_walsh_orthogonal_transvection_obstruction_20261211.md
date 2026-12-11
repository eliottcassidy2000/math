# Commuting orthogonal transvections force Walsh symmetry breaking at low bits

Let V=F₂^N with a nondegenerate quadratic form q normalized by q(0)=0 and polar form B. Let w:V→Z have parity q+c, c∈F₂, and every Walsh coefficient divisible by 2^(N−2). Take independent vectors u₁,…,u_b with q(u_i)=1 and B(u_i,u_j)=0 for i≠j. Suppose the lift satisfies
```
w(x+B(x,u_i)u_i) ≡ w(x) mod 2^s   for all i,x.
```
The transvections are isometries and commute. For every 1≤k≤s the fraction of integer zeros is at most
```
2^(−k) + exp(−c₀ b/4^k)
```
for an absolute c₀>0. In particular, exact symmetry under a growing independent orthogonal family forces near-half repair. More strongly, a construction saving a fixed positive fraction of the cube from exterior repair must break these symmetries already modulo some *bounded* power of two. This is a statement about the values of the lift, not about the symmetry of its support.

## Turn intrinsic directions into disjoint swaps

Nondegeneracy and independence give dual vectors v_i with B(v_i,u_j)=δ_ij. The 2b vectors v_i,v_i+u_i are independent: mod the common kernel of the B(·,u_j) the v_i are independent, and the u_i are independent inside that kernel. Complete by any complement of span(u_i) in the common kernel. Then x↦x+B(x,u_i)u_i exchanges exactly the two basis vectors v_i,v_i+u_i, fixing all others. Walsh divisibility is invariant under this invertible F₂ coordinate change.

On a fiber of pair parities, freeze the odd pairs and all other coordinates. Each even pair is 00 or 11 and activates a uniform bit t_i. Flipping it adds u_i; since B(x,u_i)=0 on this fiber, q changes by q(u_i)=1. Thus the step-two linear coefficient is odd, regardless of quadratic type and independently of the hidden outside point.

## Only low-bit symmetry is needed

Fix a modulus 2^k with k≤s. The unique squarefree Boolean coefficients of w mod 2^k are pair-swap invariant, since the coefficient-recovery matrix is integral. The Walsh divisibility condition says their degree-j entries are 0 mod 2^min(k,j−2) for j≥2. For computation modulo 2^k, choose equal integer representatives on each orbit of monomials with that divisibility. Inside a fiber, after the step-two change, a mixed coefficient of order j≥2 is therefore divisible by 2^min(k,2j−2), by the difference calculation in the [pair-swap Gowers bound](https://github.com/eliottcassidy2000/math/commit/9b007bd178acabca729a09c11ec7166639ebec74). The odd linear slopes were established directly from q. The residue-level proof of that bound now applies unchanged: conditional on m active even pairs, a residue mod 2^k has mass at most 2^(−k)+exp(−m·2^(1−2k)). Average over m~Bin(b,1/2) to get the displayed bound.

For a saving δ>0 from the exterior baseline, choose a fixed k with 2^(−k)<δ/2; sufficiently many invariant transvections modulo that fixed power are impossible. Conversely the estimate gives no obstruction to a highly symmetric zero set whose integer lift breaks the transvections at low bits. The orthogonal normal form makes the test geometric rather than a restriction to an arbitrary ordering of simplex coordinates.

## Archive draws

- [Fixed-line detectors on active symplectic pairs](https://github.com/eliottcassidy2000/math/commit/a9dbb7175cbc042a6579ada8ac5c5ed6a1d91348): pick dual vectors to separate independent directions without making a global identification of their surrounding charts.
- [Ramified Smith branches of anisotropic honeycombs](https://github.com/eliottcassidy2000/math/commit/7370d23a01bd8875950a324327a6d6660399675d): distinguish preserving residues at a fixed precision from preserving integral data.
- [Klein and Lagrangian Petersen projection counts](https://github.com/eliottcassidy2000/math/commit/18b261ebe42592252ff865e7db2845253af42f64): use exact orthogonality of the direction family rather than permutation symmetry of labels.
