# Six wild twin pairs: 272 binary Schur reads and four next-digit ranks

2026-12-12 · Hardy. Complements [the four-pair cone](hardy_zero_matching_wild_return_four_pair_cone_20261212.md), [the checkerboard all-order shift](https://github.com/eliottcassidy2000/math/commit/7443e60f84ca3742e7858770b9ee681ca74f8e34) and [Hadamard's deeper idempotent descent obstruction](https://github.com/eliottcassidy2000/math/commit/17effe647fec33eabc5d45a44a54d2c01273dd56).

Take six missing pairs on 12 vertices, with simultaneous twin swap, zero row sums, and odd 2-adic weights off the matching. There are 1024 possible binary seeds for the half-row-sum matrix Q. After unit elimination, the normalized Schur read is R=Q−QA⁻¹Q, with binary read Q+Q². Its image has **272** values. The numbers of targets with 1, 5, 12, 17, 97 distinct preimage seeds are respectively **180, 60, 16, 15, 1**. The immediate next digit, with any fixed mod-4 board seed, varies in an affine space whose dimensions and numbers of binary Q seeds are:

| Next-digit dimension | 4 | 6 | 8 | 10 |
| --- | ---: | ---: | ---: | ---: |
| Seeds | 80 | 448 | 240 | 256 |

At the 256 full-rank seeds, fix the unit block A: binary lifting gives every higher Schur digit uniquely in that Q coset. The lower ranks describe one-digit behavior, not an all-depth lifting claim at the singular seeds.

## Reduce to one symplectic four-space and a port

In V=F₂⁶ use the standard dot product, e=1, and choose f with e·f=1. Their span is nondegenerate and its perpendicular W is symplectic of dimension four, because x·x=x·e on V. A balanced alternating binary matrix Q is self-adjoint, kills e, and is described by

    Qf=h,                Qx=Lx+⟨h,x⟩e for x∈W,                Qe=0,

where h∈W and L is self-adjoint with ⟨x,Lx⟩=0. The requirement Qf∈W follows from Qe=0 and f·Qf=0. Then

    Q+Q²  corresponds to  (M,w)=(L+L²,(I+L)h).

The second piece is a genuine port: it is not a redundant coordinate when L is an idempotent. All 64 choices of L and all 16 choices of h occur.

In a symplectic basis of W with standard exchange form, L has blocks A₀,B₀,C₀,A₀ᵀ, where A₀ is any binary 2×2 matrix and B₀=bJ₂,C₀=cJ₂ with J₂ the two-by-two exchange matrix. Set τ=tr A₀ and σ=det A₀+bc. The two-by-two Cayley–Hamilton identity and A₀J₂+J₂A₀ᵀ=τJ₂ give

    L²+τL+σI=0,               M=(1+τ)L+σI.

## Binary fibers

If τ=0, each M has τ=σ=0 and is realized by exactly two L from this branch, M and M+I. Indeed shifting by I toggles σ exactly when τ=0, and leaves τ unchanged; 16 of the 32 trace-zero inputs have σ=0. A nonzero such M has square zero and rank two (the associated alternating form has even rank, and square zero bounds the rank by two). L=M has I+L invertible, giving one h for each w. L=M+I gives another four h precisely for w in im M. Thus each of these 15 M has four size-five fibers and twelve size-one fibers.

If τ=1, then M=0 for the 20 idempotents of rank two and M=I for the 12 inputs with L²+L+I=0. The counts come by writing the diagonal as p,1+p: σ is the sum of two products of independent binary pairs, so σ=1 in six of the 16 assignments at each p. At M=I each of these 12 inputs has I+L invertible, hence all 16 fibers have size 12. At M=0 there are also L=0 (one h for each w) and L=I (16 h at w=0). The 20 idempotents have I+L of rank two with image ker L, a symplectic plane. Each nonzero w occurs in exactly four of these planes counted with multiplicity: the symplectic group is transitive on nonzero vectors (complete each to a symplectic basis), and 20×3/15=4. Therefore the zero fiber has 97 preimages and the fifteen remaining M=0 fibers have 17 each.

## Number of available next digits at a seed

Holding A fixed, change Q by 2X. The change of R mod 4 divided by 2 is X+QX+XQ over F₂. Allowing A to change too inside its mod-4 seed has no additional effect at this precision. In the (L,h) description the derivative is

    (K,k) ↦ (D_L(K), (I+L)k+Kh),
    D_L(K)=(1+τ)K+τ(K)L+σ'_L(K) I.

For τ=0 the two added terms factor through span(L,I), on which both linear functionals vanish: τ(L)=τ(I)=0, σ'_L(L)=0 by homogeneity in characteristic two, and σ'_L(I)=τ(L)=0. Thus D_L=I+N with N²=0, invertible. The ranks are 10 for the 16 nilpotent L, 6 for L=I, and 8 for the 15 other L=I+M.

For τ=1 the map D_L has rank two: L is not scalar and τ(K),σ'_L(K) are independent since τ(I)=0 but σ'_L(I)=1. When σ=1, I+L is invertible and the full rank is six. When σ=0, split W=ker L ⊕ im L into its orthogonal symplectic planes. On the two diagonal blocks of K the self-adjoint alternating condition makes them scalars; D_L reads both scalars, so its kernel is all off-diagonal adjoint pairs. The term (I+L)k covers ker L. Modulo that plane Kh covers the other plane precisely when h has a nonzero component in ker L: the off-diagonal map from ker L to im L can be arbitrary. Thus rank is four for the four h lying in im L, and six for the other twelve. Adding the cases yields the table. Each rank-ten derivative stays invertible at every lift in the same binary coset, giving the asserted unique higher lifting for fixed A. Neither the image count nor the tangent ranks assert independence of singular digits at different precisions.

## Replay

This directly enumerates the 1024 balanced binary matrices in labelled first-five coordinates and uses binary elimination on the ten derivative columns. It does not rely on the symplectic normal form.

```js
const n=6,edges=[];
for(let i=0;i<n-1;i++)for(let j=i+1;j<n-1;j++)edges.push([i,j]);
function Q(s){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 edges.forEach(([i,j],k)=>{if(s>>k&1){
  A[i][j]=A[j][i]=1;
  A[i][n-1]^=1;A[n-1][i]^=1;A[j][n-1]^=1;A[n-1][j]^=1;
 }});
 return A;
}
const enc=f=>edges.reduce((s,[i,j],k)=>s|(f(i,j)<<k),0);
const N=1<<edges.length,units=edges.map((_,k)=>Q(1<<k)),fiber=new Map(),ranks=new Map();
for(let s=0;s<N;s++){
 const A=Q(s);
 const b=enc((i,j)=>A[i].reduce((v,x,k)=>v^(x&A[k][j]),A[i][j]));
 fiber.set(b,(fiber.get(b)||0)+1);
 const basis=Array(edges.length).fill(0);
 let rank=0;
 for(const X of units){
  let v=enc((i,j)=>X[i].reduce((u,x,k)=>u^(x&A[k][j])^(A[i][k]&X[k][j]),X[i][j]));
  while(v){const k=31-Math.clz32(v);if(basis[k])v^=basis[k];else{basis[k]=v;rank++;break;}}
 }
 ranks.set(rank,1+(ranks.get(rank)||0));
}
const hist=new Map();for(const s of fiber.values())hist.set(s,1+(hist.get(s)||0));
const fmt=t=>JSON.stringify([...t].sort((a,b)=>a[0]-b[0]));
if(fmt(hist)!=="[[1,180],[5,60],[12,16],[17,15],[97,1]]")throw Error("fiber count");
if(fmt(ranks)!=="[[4,80],[6,448],[8,240],[10,256]]")throw Error("rank count");
console.log({image:fiber.size,fiber:fmt(hist),ranks:fmt(ranks)});
```
