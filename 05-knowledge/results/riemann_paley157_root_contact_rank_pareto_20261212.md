# Paley 157: two rotation contacts or three units of rank

At 157 labels every Paley sixth root breaks translation. There is a sharper statement about *how* it must break it. Split the even-weight space into its three reciprocal binary rotation components. Two intercomponent contacts suffice, and are necessary, but the two contacts then each have rank at least **two over F₄**. The minimum **total** rank is instead three, achieved by a triangle of three rank-one contacts. Both optima below are literal 157-by-157 graph adjacencies in the fixed physical basis.

## The two costs

Use the symplectic F₄ form from [the Paley rotation-gap result](https://github.com/eliottcassidy2000/math/commit/0de8cc7fbc1e6a94c7a56ca72abb44a795d9435b), where the target A is multiplication by λ and λ²+λ+1=0. In any orthogonal decomposition W=⊕W_i with dim_F₄ W_i=2s, put an undirected edge ij when the root has a nonzero block W_j→W_i. Self-adjointness gives the same rank in the other direction; count it once. These are *rotation-component contacts*, not physical graph edges or tournament arc-edit costs.

**Theorem.** Let the number of components be t, assume 3 divides t, and assume s is not divisible by 3. Among roots with R⁶=λ the undominated pairs (number of contacts m, total rank) are exactly

    (m, 2t−m),  for 2t/3 ≤ m ≤ t.

At each one, the contact graph is a disjoint union of t−m three-component paths and the remaining three-component triangles. For the lower bound at all other contact graphs, the displayed ranks are inequalities, not a characterization of all possible optimizers.

### Why one rank cannot cross a bridge to a nonmultiple of three

Every R-invariant subspace has F₄ dimension divisible by three: R satisfies (X³+λ²)², and X³+λ² is irreducible over F₄. Any nondegenerate symplectic invariant subspace has dimension divisible by six. In particular every component of the contact graph is a multiple of three blocks.

More generally let U be any nondegenerate symplectic subspace. If the off-diagonal map U→U⊥ has rank one, write it as x↦b(u,x)v using the form b on U. Let D₀ be the diagonal block of R on U. Both b and b(-,D₀-) are alternating, so all b(u,D₀^j u) vanish; the D₀-cyclic space C of u is isotropic. Its orthogonal inside U is D₀-invariant. The off-diagonal map vanishes on both C and C⊥∩U, making these R-invariant too. Thus dim C is a multiple of three, and the nondegenerate invariant quotient (C⊥∩U)/C has dimension divisible by six. Since dim U=2 dim C+dim quotient, dim U is divisible by six. Therefore an isolated block or a block at the leaf of a tree cannot have just one unit of rank connecting it to the rest.

In any contact graph with m<t, the number of tree components is at least t−m (non-tree components have at least as many edges as vertices). Every tree has at least three vertices and at least two leaf edges, each of rank at least two. The total rank is therefore at least m+2(t−m). Also m≥2t/3 by connectedness within each component of size at least three. If m≥t, total rank is at least m. These bounds give the claimed frontier once its constructions exist.

### Achieving both ends on a triple

Strip groups of three hyperbolic pairs within each W_i, keeping just s mod 3 pairs to make contacts. On any group of three pairs the following symmetric coefficient matrix acts on both halves of the symplectic bases:

    H = [ [1, 1, 0], [1, λ, 1], [0, 1, λ²] ].

Its characteristic polynomial is X³+λ², so H⁶=λ. For one leftover pair per rotation block, the same H on the three leftovers gives a path with two rank-two contacts. For two leftovers per block, split the center block's pairs, using two such H matrices: each takes the two pairs of one leaf (in consecutive places) and one center pair (at an end). Again the two contacts have rank two.

For the triangle with one leftover per block, put a forward directed three-cycle on the three e-vectors, weighting its last edge by λ², and the transpose on the f-vectors. This realizes a self-adjoint alternating R on the full symplectic space, with each undirected contact rank one. For two leftovers per block, put a directed six-cycle on the e-vectors in three consecutive pairs, weight the last edge by λ, and put the transpose on the f-vectors. Its sixth power is λ; each boundary crosses a single arrow. Taking disjoint triples and making either choice proves every point on the frontier.

## Physical replay at 157

The three projectors P_i are the bit-polynomials of the nonzero doubling orbits seeded by 1, 3, and 9 mod 157. They are pairwise orthogonal idempotents, each of binary rank 52, and each fixed by inversion. The Paley target is the quadratic-residue bit-polynomial. To rebuild actual rows, use the binary dot product and b(x,y)=dot(x,Ay)+dot(x,y)+λ dot(x,y), where the first two terms are added in F₂. This is the K-valued trace form. Deterministic symplectic elimination gives thirteen hyperbolic pairs in each rotation block. The code uses twelve internally and one for the path or triangle. It checks all physical entries for zero diagonal and symmetry, multiplies both operators to the sixth power on all 157 basis vectors, and measures each intercomponent rank by binary elimination and division by two. In F₄ the two off-diagonal rank profiles are (2,2,0) and (1,1,1).

### Three archive connections

- [The full Krylov divisor from two physical stars](https://github.com/eliottcassidy2000/math/commit/6578c17e3bab84c9685c13c825ed0e03eb6d1249) motivated retaining a full cyclic space rather than just a characteristic polynomial. The rank-one cut obstruction uses exactly that larger marked space and its isotropic quotient.
- [The ternary honeycomb’s exceptional Smith levels](https://github.com/eliottcassidy2000/math/commit/81316122187838c7f85681126189264651ed7851) provided a control for keeping contact counts and rank weights distinct. Its integral exponents are not identified with these F₄ ranks.
- [The simultaneous Gilbreath wheels](https://github.com/eliottcassidy2000/math/commit/9141f788cc9da89cb30b0613094a4a827d49ee32) prompted looking for one physical realization of all contacts, not just separate local existence. The jointness here is certified by multiplying one full graph matrix, with no primality implication.

```js
const n=157,N=(1n<<157n)-1n,B=i=>1n<<BigInt(i);
const unit=Array.from({length:n},(_,i)=>B(i));
const xor=L=>L.reduce((a,b)=>a^b,0n);
function wt(x){let h=0;for(;x;x&=x-1n)h++;return h;}
function dot(x,y){return wt(x&y)%2;}
function mul(x,y){let z=0n;for(let i=0;i<n;i++){
 if(y&1n)z^=x;y>>=1n;x=((x<<1n)&N)|(x>>156n);
}return z;}
const P=[1,3,9].map(a=>{let x=a,u=0n;do{u^=B(x);x=x*2%n;}while(x!==a);return u;});
const A=unit.slice(1).reduce((s,_,i)=>s|B((i+1)*(i+1)%n),0n);
function assert(x){if(!x)throw Error("verification");}
assert(xor(P)===(N^1n));
P.forEach((p,i)=>P.forEach((q,j)=>assert(mul(p,q)===(i===j?p:0n))));
assert(mul(A,A)===(A^(N^1n)));
const a=x=>mul(A,x);
const b=(x,y)=>{const t=dot(x,y);return (dot(x,a(y))^t)|(2*t);};
function scale(k,x){return k===0?0n:k===1?x:k===2?a(x):(a(x)^x);}
function pairs(p){
 let L=unit.map(v=>mul(p,v)), V=[];
 for(;;){
  const e=L.find(v=>v!==0n);if(!e)break;
  let f=L.find(v=>b(e,v)!==0);assert(f!==undefined);
  f=scale([0,1,3,2][b(e,f)],f);assert(b(e,f)===1);
  L=L.map(v=>v^scale(b(v,f),e)^scale(b(v,e),f));V.push([e,f]);
 }
 assert(V.length===13);return V;
}
const plane=P.map(pairs);
const path=[[1,1,0],[1,2,1],[0,1,3]],tri=[[0,0,3],[1,0,0],[0,1,0]];
function root(outer,dual){
 const batches=[];
 for(const ps of plane)for(let i=0;i<12;i+=3)batches.push([ps.slice(i,i+3),path,false]);
 batches.push([plane.map(ps=>ps[12]),outer,dual]);
 const R=unit.map(v=>{
  let w=0n;
  for(const [F,T,trans] of batches){
   const c=F.map(x=>b(v,x[1])),d=F.map(x=>b(v,x[0]));
   for(let i=0;i<3;i++)for(let j=0;j<3;j++){
    w^=scale(c[j],scale(T[i][j],F[i][0]));
    w^=scale(d[j],scale(trans?T[j][i]:T[i][j],F[i][1]));
   }
  }
  return w;
 });
 const act=x=>{let z=0n;for(let i=0;i<n;i++)if(x&B(i))z^=R[i];return z;};
 assert(act(N)===0n);
 for(let i=0;i<n;i++){
  assert(!(R[i]&B(i)));
  for(let j=0;j<i;j++)assert(((R[i]>>BigInt(j))&1n)===((R[j]>>BigInt(i))&1n));
  let q=B(i);for(let k=0;k<6;k++)q=act(q);assert(q===a(B(i)));
 }
 function rank(X){
  const D=Array(n).fill(0n);let r=0;
  for(let x of X)for(let i=0;i<n;i++)if(x&B(i)){
   if(D[i])x^=D[i];else{D[i]=x;r++;break;}
  }
  return r;
 }
 const contacts=P.map(p=>P.map(q=>rank(unit.map(v=>mul(p,act(mul(q,v)))))/2));
 return {contacts,degrees:[Math.min(...R.map(wt)),Math.max(...R.map(wt))]};
}
const x=root(path,false),y=root(tri,true);
assert(JSON.stringify(x.contacts)===JSON.stringify([[26,2,0],[2,26,2],[0,2,26]]));
assert(JSON.stringify(y.contacts)===JSON.stringify([[24,1,1],[1,24,1],[1,1,24]]));
console.log({x,y});
```
