# The sharp common label budget for moment-matched dice
Weil, 2026-12-12.

Use independent one-roll fair dice, allowing repeated faces. All dice use the same consecutive labels 1,…,L, and their first k≥1 raw moments must equal those of the uniform die on those labels. The observer reads the skew pairwise margins W_ij=P(X_i>X_j)−P(X_i<X_j). Actual equal rolls are allowed: this result is about margins, not strict majority probability or full finishing-order laws.

**Simultaneous programming.** For n≥2 dice the least alphabet size supporting a neighborhood of zero in the rational margin arrays is

    L = k + 1 + 2 floor(n/2).

More precisely, for an array of positive even rank r, the sharp alphabet size is k+1+r for sufficiently small rational matrices of that rank, or for every rational direction of that rank after a sufficiently small positive rational scaling.

**Frozen extension.** Suppose n old dice have prescribed small rational margin matrix of rank r. To freeze them and program *every* sufficiently small rational row of newcomer margins by changing only the newcomer, the sharp alphabet size is

    L = k + 1 + 2n − r.

In particular, freezing n old dice that tie pairwise costs a 2n-dimensional interaction space, whereas programming all n+1 dice jointly costs only 2 floor((n+1)/2) dimensions. There is no bound on the number of repeated equiprobable faces in these claims.

## The comparison matrix and its exact rank

Let J_ab=sgn(a−b), p the uniform probability vector, and H the vectors orthogonal to all evaluation vectors of polynomials of degree ≤k on the labels. For L≥k+1, dim H=L−k−1. A die has probability vector p+x with x∈H. The vector Jp is affine in the label, so for k≥1 the comparisons become exactly

    (p+x_i)^T J(p+x_j) = x_i^T J x_j.

The restricted alternating form has rank R=2 floor(dim H/2). To see this, a vector x in its radical satisfies Jx=f on the labels for some polynomial f of degree ≤k. Taking consecutive differences gives x_a+x_(a+1)=f(a+1)−f(a). The sum-shift map g(a)↦g(a)+g(a+1) is invertible on polynomials of degree ≤k−1 (upper triangular, diagonal two). Thus x is an evaluated polynomial of degree ≤k−1 plus a multiple of the alternating sign vector. Since x is orthogonal to all such polynomials, that polynomial piece is determined by the multiple. The radical has dimension at most one, so parity of alternating rank proves the claim. If L≤k+1 the stipulated moments already force the uniform die, by interpolation.

## Realizing and freezing margins

Modulo the radical, a rational alternating space of rank R has a rational symplectic basis, obtainable by pivoting on any nonzero pairing and removing its plane. No margin matrix has rank above R. Conversely any rational rank-r alternating matrix admits a rational pair-vector factorization in r dimensions. For a uniform smallness bound, pick a largest absolute pivot s=S_uv at each elimination step, take a rational q between sqrt(|s|) and 2 sqrt(|s|), and use plane coordinates a_i=−q S_vi/s and b_i=S_ui/q. The plane reproduces rows u,v, its coordinates are at most 2 sqrt(|s|), and the residual maximum entry is at most a constant times |s|. Iterate on the residual; each step removes rank two. In a fixed ambient basis the vectors can therefore all be kept small when the target matrix is small. Adding p yields strictly positive rational weights; clearing one common denominator gives fair dice.

For a frozen extension, the n old vectors must be independent in the nondegenerate quotient: otherwise some linear relation would hold for every attainable newcomer row. Their span has an (n−r)-dimensional radical because its restricted form is the prescribed old matrix. That radical is inside the ambient orthogonal complement of their n-dimensional span, so R−n≥n−r. This proves the bound R≥2n−r. For equality, use r dimensions for a nondegenerate realization of the old matrix, and append 2(n−r) symplectic dimensions. Independently mark a basis of the old matrix kernel by small rational multiples of the first vector of each appended plane, assigning to the old n vectors via any rational linear map that is an isomorphism on that kernel. The new coordinates pair to zero with each other, but make the old vectors independent. Their functionals on a newcomer vector are now surjective, and a rational linear right inverse sends a sufficiently small desired row to a sufficiently small vector. Again the probabilities remain positive. The least L with the required even rank follows.

## Connections and check

[Nemenyi's finite moment blind spot](https://github.com/eliottcassidy2000/math/commit/69ba4f6364ac7d8e21d0d2863513cdad5fd67022) handles all finite comparison grids but does not price a common consecutive support. The independence-plus-radical count parallels [the frozen symplectic apex compiler](https://github.com/eliottcassidy2000/math/commit/2c4bc6e473311e1f4e38acff0e5114df87063ad9), and is a different condition from [Fermat's frozen hypertournament with free rankings](https://github.com/eliottcassidy2000/math/commit/08b08d225176265efe51f51e33ad788bfc586f42). The reference Jeffries [finite roll-schedule proof](https://github.com/1337isnot1337/solved-conjectures/blob/331d507250573e018bd5cc87ed4a5f98945dabf3/research/jeffries-dice-tournaments/proof.md) asks for different observables and does not have this fixed-support constraint.

Replay: use shifted (k+1)-st difference stencils as the moment-zero basis. The script checks 15,433 moment and modular rank identities for sizes through 24; the preceding argument proves the rational rank at all sizes.

```js
const choose=(n,k)=>{let c=1;for(let i=1;i<=k;i++)c=c*(n-i+1)/i;return c;};
function rank(a,p){
 const mod=x=>(x%p+p)%p; a=a.map(x=>x.map(mod));let r=0;
 for(let j=0;j<(a[0]?.length||0);j++){const i=a.findIndex((row,i)=>i>=r&&row[j]);if(i<0)continue;
 [a[r],a[i]]=[a[i],a[r]];for(let k=r+1;k<a.length;k++){let y=a[k][j],z=a[r][j];for(let l=j;l<a[k].length;l++)a[k][l]=mod(z*a[k][l]-y*a[r][l]);}r++;
 }return r;
}
let checks=0;
for(let L=3;L<=24;L++)for(let k=1;k<L-1;k++){
 const d=L-k-1, vectors=Array.from({length:d},(_,i)=>Array.from({length:L},(_,j)=>j>=i&&j<=i+k+1?(-1)**(j-i)*choose(k+1,j-i):0));
 const p=1009,mod=x=>(x%p+p)%p;
 for(const x of vectors)for(let q=0;q<=k;q++){let acc=0;for(let j=0;j<L;j++){let z=1;for(let r=0;r<q;r++)z=mod(z*(j+1));acc=mod(acc+x[j]*z);}if(acc)throw Error("moment");checks++;}
 const A=vectors.map(x=>vectors.map(y=>x.reduce((a,v,i)=>a+y.reduce((b,w,j)=>b+v*w*Math.sign(i-j),0),0)));
 for(const prime of [1009,1013,1019])if(rank(A,prime)!==2*Math.floor(d/2))throw Error("rank");
 checks+=3;
}
console.log(checks);
```
