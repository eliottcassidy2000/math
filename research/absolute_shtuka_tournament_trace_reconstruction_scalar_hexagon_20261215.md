# An integral tournament read-bank and the scalar missed by its prime hexagon

**Exact reconstruction theorem in a marked finite transport model.** This is a test for a putative absolute shtuka, not a construction over Spec Z. Build from the [reconstruction baseline](https://github.com/eliottcassidy2000/math/tree/main/05-knowledge/results/absolute_reconstruction_20261209), the [binary tournament Wilson dictionary](https://github.com/eliottcassidy2000/math/blob/face24169b09d0a3606e0c0da5ba2fcff4b9d32e/05-knowledge/results/session34_gauge_representations_20261023/gauge/SIMPLICIAL_WILSON_FANO.md), the [dyadic comparison algebra](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3), and the [ordered-prime hexagon](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab).

## 1. Reconstruct linear transports from a saturated marked trace bank

Let R be a commutative local ring or Z, and assign an invertible rank-two R-linear map to each edge of a labelled tournament. The arrow selects which map is stored; backwards traversal uses its inverse and does not require a reversed arrow in the tournament. Gauge acts by changing basis separately at the vertices. Mark a root and the star of paths from that root. Gauging those transports to the identity leaves each non-star edge as a based triangle holonomy, and the residual gauge is simultaneous conjugation at the root.

Mark four known words in the based holonomies (linear combinations with prescribed R coefficients also work). In a realization call their values E_1,…,E_4. Keep
    G_ij = tr(E_i E_j),
    C_ijk = tr(E_i E_j E_k),
    V_ij = tr(H_i E_j) for every based triangle H_i.
Assume det G is a unit. Then the E_i form a basis of M_2(R). In fact in matrix-unit coordinates det G is minus the square of the basis determinant. Given any X in the algebra, the four reads tr(XE_j) give its coordinates by applying G^{-1}. Use this first to recover all structure constants of E_i E_j, then to recover each H_i. The reconstruction commutes with change of coefficient ring and reduction modulo p^n wherever the same Gram determinant remains a unit. If the transcripts arise from two realizations, they determine an R-algebra isomorphism of the two full matrix algebras. This is inner: the images F_ij of matrix units give a rank-one direct summand im F_11; choose its generator v and take F_21v as the second basis vector. Such a generator exists over a local ring and over Z. Thus the saturated read-bank determines the graph transports up to vertex GL_2 gauge.

For a determinant-one rooted gauge, an intertwiner is unique up to scalar since its centralizer commutes with all matrix units. Its determinant class in R×/(R×)² is therefore the precise additional obstruction. Over Z only its orientation sign remains; over Z_p at odd p this class is determined modulo p, and over Z_2 it is determined modulo 8. This is a benchmark *on the saturated sector*. The existing examples where the Gram lattice is not saturated are not contradicted.

## 2. Reconstruct a semilinear arm, then test the overlap it cannot read

Let σ_p be specified commuting coefficient automorphisms. An arm F_p=A_p σ_p is invertible and acts on the comparison algebra by the semilinear automorphism α_p(X)=F_p X F_p^{-1}. Ordinary traces of an unclosed semilinear arm are not used as gauge invariants. Instead read tr(α_p(E_i) E_j). At the same saturated bank these determine α_p on the whole comparison algebra, because σ_p is known. Once the action is realizable, **the arm is determined up to just one unit scalar**: the ratio of any two implementations of α_p is R-linear and centralizes the whole matrix algebra. A rooted frame plus a read of one unit marked matrix coefficient of A_p fixes that scalar exactly. If the scalar is not marked, keep the following overlap class instead of silently selecting commuting lifts.

Suppose the induced α_p commute. Their arms need only satisfy
    F_p F_q = κ_pq F_q F_p,
with κ_pq∈R×. Replacing F_p by u_pF_p changes κ_pq by
    (u_p σ_p(u_q))/(u_q σ_q(u_p)).
For three distinct labels, reversing the product by the two reduced exchange words gives
    κ_pq σ_q(κ_pr) κ_qr = σ_p(κ_qr) κ_pr σ_r(κ_pq).
The displayed equality is coherence of the overlap class, not its vanishing. Strictly commuting lifts exist in this model exactly when units u_p make every adjusted κ_pq equal to 1. The normal form, action reconstruction and overlap equation all commute with reduction; they do not assert arithmetic-geometric descent, a global lattice selection, or height positivity.

## 3. A missing sign survives every 5-adic digit

Over Z_5 take both coefficient actions to be the identity (distinct *marks*, not genuine arithmetic Frobenii). Lift i≡2 mod 5 with i²=−1 and put
    X = [[0,−1],[1,0]],   Z = diag(i,−i).
Both have determinant 1 and XZ=−ZX. The four matrices I,X,Z,XZ are a basis modulo 5, hence at every 5-adic precision; the mixed trace Gram is diagonal (2,−2,−2,−2). For an actual tournament carrier use four labelled vertices, any fixed arrows, root-star maps the identity, and put X,Z,I on the three remaining stored arrows. A reversed storage convention just inverts the corresponding based value.

Conjugation by X and Z commutes on every matrix, so the recovered projective chart passes all commuting-action checks. Yet its κ is −1 at every precision, and with σ identity unit changes cannot alter it. Even the determinant-one condition does not repair the descent. This is a concrete extra read that the full saturated tournament trace bank plus the induced one-arm actions cannot replace by projective coherence.

## Archive draws

- [Lucas guarded half-clearance](https://github.com/eliottcassidy2000/math/commit/043b760966ec2baa280cd848c2f38d43cac2c643): keeping the full chamber is a separate guard beyond a visible return; here the scalar overlap is the guard beyond the induced action.
- [Collatz endpoint continuation fibers](https://github.com/eliottcassidy2000/math/commit/99b613bdc11306d7dc3d2e9c9151edb334e2b24c): words in the same projected fiber require a retained offset; here a trace pairing selects coordinates before conjugacy forgets the common frame.
- [Euler’s amicable factor-pair certificate](https://github.com/eliottcassidy2000/math/commit/b43143a94542dc7f2da419ebb814efdd68c9e9c8): a projected numerical equality does not replace the marked factor witness.

## Exact replay

```js
const I=[1n,0n,0n,1n], X=[0n,-1n,1n,0n];
const M=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
const tr=([a,b,c,d])=>a+d, neg=A=>A.map(x=>-x),eq=(A,B,p)=>A.every((a,i)=>(a-B[i])%p===0n);
const ok=(x,m)=>{if(!x)throw Error(m);};
let i=2n,m=5n;
for(let j=1;j<=10;j++){
 const Z=[i,0n,0n,-i], E=[I,X,Z,M(X,Z)];
 ok((i*i+1n)%m===0n,"root");
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)
  ok((tr(M(E[a],E[b]))-(a===b?(a? -2n:2n):0n))%m===0n,"Gram");
 ok(eq(M(X,Z),neg(M(Z,X)),m),"scalar cocycle");
 for(const A of E){
  const Ax=B=>M(M(X,B),neg(X)),Az=B=>M(M(Z,B),neg(Z));
  ok(eq(Ax(Az(A)),Az(Ax(A)),m),"adjoint commute");
 }
 const n=m*5n;let t=0n;
 for(;t<5n;t++)if(((i+t*m)**2n+1n)%n===0n)break;
 ok(t<5n,"lift");i+=t*m;m=n;
}
```
