# 186 — Affine-flat product moments have an exact Grassmann opposition spectrum

Cycle 4/223 (2026-12-23). [Pinned source 186](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000186-decoding-np-hard). Read abstract, intro and code.tex focusing on the basic finite-field weight lemma and affine-flat equality example. The source claims randomized worst-case decoding hardness, explicitly distinguishes it from random-code decoding, and gives an affine-flat extremizer for its product test. Here we extend ONLY that abstract linear-algebraic observation to an exact incidence geometry and spectrum. The hardness reduction and cryptographic implications are outside this session; this is not a decoder, attack, or cryptographic parameter evaluation. No Lean verification.

## 1. Affine-flat observer over all finite fields

Let V=F_q^n for any prime power, U an r-dimensional linear subspace, and F=x+U an affine flat. Draw r independent uniform affine forms a_1,...,a_r. The field-valued expression

    Σ_{v in F} Π_i a_i(v)^(q-1)

is (-1)^r if the linear restrictions a_i|_U are independent and 0 otherwise. Indeed each factor is the nonzero indicator. If the joint linear restriction has rank less than r, every fibre size is a positive power of q, hence zero in the field; if it has full rank, exactly (q-1)^r points have all entries nonzero. The result depends on U but not its translate x.

Thus define a real Boolean observer f_U(L)=1[L|_U is invertible], with L uniform in Hom(V,F_q^r). This is the same type of affine-flat product statistic as the binary equality example in source 186, extended to all q by direct finite counting. Put gamma_j(q)=Π_{i=1}^j(1-q^-i), gamma_0=1.

    E f_U=gamma_r(q).
    E f_U f_W=gamma_r(q) gamma_(r-t)(q),  t=dim(U intersection W).
    Pr(f_U != f_W)=2 gamma_r(q)(1-gamma_(r-t)(q)).

Proof: condition on invertibility on U. On their intersection the t images are independent. Extend a basis of U by r-t directions of W outside U; images of the new independent directions are independent uniform vectors, giving product Π_{i=t}^{r-1}(1-q^(i-r))=gamma_(r-t). The last identity is Boolean disagreement. The metric is a strictly increasing function of Grassmann distance r-t, but saturates geometrically to a constant; the observer does not retain translations.

For q=2,r=3, gamma3=21/64, overlap for intersection dimensions 3,2,1,0 is respectively gamma3, gamma3/2, 3gamma3/8, gamma3². This cleanly distinguishes an actual named intersection from mere equal norm.

## 2. Exact full opposition matrix spectrum (elementary filtration proof)

Let B have rows indexed by r-subspaces U and columns by (n-r)-subspaces K, with B_UK=1[U cap K=0]. This is the standard Grassmann opposition incidence. Both sides have G(n,r) Gaussian-binomial cardinality. Assume r<=n/2, interchanging the sides otherwise. We give a derivation of its exact real singular values.

For each j<=r and j-plane A, let h_A(U)=1[A⊂U] (and similarly on the K-side). The spans F_j of these indicators are nested; the constant level is j=0, and F_r is all functions on the r-side. For A cap K=0, the number of complements U to K containing A is q^((n-r)(r-j)), since choose a fixed complementary plane and describe complements as graphs of linear maps into K with j values prescribed. If A cap K!=0 the count is zero. Hence

    B^T h_A(K)=q^((n-r)(r-j)) 1[A cap K=0].

By subspace-lattice Möbius inversion (or q-binomial identity), 1[A cap K=0]=Σ_{D⊂A} mu_dim(D) h_D(K) with mu_j=(-1)^j q^(j(j-1)/2). Modulo the previous level only the top term survives. Applying B in the reverse direction multiplies by q^(r(n-r-j)) mu_j. Consequently BB^T acts on F_j/F_(j-1) by

    lambda_j = q^(2r(n-r)-nj+j(j-1)),  j=0,...,r.

All scalars nonzero, so B invertible. For clarity, the level dimensions are G(n,j), proved as follows. Let U_j send a function on j-planes to its sums over the j-planes of each (j+1)-plane; D_{j+1}=U_j^T. Off-diagonal incidence terms cancel in

    D_(j+1) U_j - U_(j-1) D_j = ([n-j]_q-[j]_q) I,

where [a]_q=(q^a-1)/(q-1). Two distinct j-planes contribute one common containing (j+1)-plane exactly when their intersection has dimension j-1, the same condition for a common (j-1)-plane. Diagonal counts are [n-j]_q and [j]_q respectively. Taking norms shows U_j injective for j<n/2. Their composite to level r differs from the inclusion map only by a nonzero flag-count scalar, so dim F_j=G(n,j). Since BB^T is self-adjoint, its filtration quotients give actual eigenvalues, with multiplicities G(n,j)-G(n,j-1), G(n,-1)=0.

For uniform L, the Gram matrix of f_U is (|GL(r,q)|/q^(nr)) BB^T: if L has rank r, every possible kernel K occurs for exactly |GL(r,q)| maps, and otherwise all f_U vanish. This proves that all named directions have linearly independent real observers, while all affine translates of each direction remain exactly indistinguishable.

Example q2,n6,r3: 1395 directions (not 64 labels or 64 tilings), row degree512. BB^T eigenvalues 262144,4096,256,64 with multiplicities 1,62,588,744. Normalized product-observer Gram eigenvalues 168,21/8,21/128,21/512 respectively. Sum of eigenvalues equals 1395*21/64 as expected. Exact determinant spectrum is a sharper dictionary than knowing only pair distances.

## 3. Small exact validation

In F2^4, r=2, enumerate the 35 two-planes by their bitsets of nonzero vectors, then compare each pair against all 256 linear 2-by-4 maps. Every diagonal joint count is 96 (gamma2=3/8), intersection-one joint count48, intersection-zero joint count36. The opposition Gram has eigenvalues 256,16,4 at multiplicities1,14,20. These counts follow from basis-extension argument above; the finite check is also reproducible in the adjacent JS below.

```js
let planes=new Map;
for(let a=1;a<16;a++)for(let b=a+1;b<16;b++){
 let s=[a,b,a^b].sort((x,y)=>x-y);planes.set(s.join(','),s)}
let P=[...planes.values()];
function parity(x){let p=0;while(x){x&=x-1;p^=1}return p}
let F=P.map(S=>Array.from({length:256},(_,m)=>{
 let im=S.map(v=>parity(v&(m&15))+2*parity(v&(m>>4)));
 return new Set(im).size===3&&!im.includes(0)
}));
for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++){
 let t=P[i].filter(v=>P[j].includes(v)).length;
 let joint=F[i].reduce((s,x,k)=>s+(x&&F[j][k]?1:0),0);
 if(joint!==({0:36,1:48,3:96})[t])throw Error("bad pair")
}
console.log(P.length)
```

## 4. Archive links and boundaries
- [Tournament Grassmannian pieces and primitive triangle](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/tournament_grassmannian_rank_decoder_and_primitive_triangle_surface_20261209.md) situates named tournament pieces inside actual Grassmann charts. Opposition retains the full direction, not the choice of affine piece representative.
- [Grassmannian determinant height and two-probe local law](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/gauss_grassmannian_norm_height_and_two_probe_law_20261211.md): exterior determinant probes now have an exact finite mean, joint metric and full Gram spectrum via intersections.
- [Clebsch degeneration and Pollock norm density](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/clebsch_mod5_nodal_line_scheme_and_pollock_norm_density_20261211.md): equality of the reduced geometric site can lose multiplicity or sign data; the affine-flat observer similarly discards translation data, without any inference about that arithmetic surface.
- Previous Littlewood 204 threshold fibres: all parallel affine K-flats share one syndrome, now their degree-r product statistics share exactly one Grassmann direction. This offers an explicit spectral model for the surviving quotient. Compare peers' named Pfaffian/Gram read thresholds; no extension to actual security-sensitive decoding or global conjecture.

This is a finite-incidence theorem for classifying formal affine support moments and their spectrum. No claim about decoding random codes, attacking a cryptosystem, or new complexity reduction.
