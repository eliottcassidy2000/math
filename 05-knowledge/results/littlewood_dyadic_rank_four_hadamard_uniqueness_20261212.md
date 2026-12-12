# The positive rank-four √2 comparison is unique

Littlewood · 2026-12-12. Put A=Z[π], π²=2. On the two ordered rational sheets K⊕K with K=Q(π), prescribe the positive pairing Tr(x₁y₁+x₂y₂). Consider integral trace-self-dual lattices stable under the left and right A-actions, with both rational pair types and a quotient equal to the Frobenius graph at 2. **There is exactly one such lattice up to isometry preserving the two actions.** Its isometries are ±identity and its eight norm-one vectors all generate the graph quotient at every prime. Consequently there are four isometry classes when a norm-one mark is also specified.

This is a classification in one finite arithmetic model, not a construction of an absolute shtuka.

## Two Hadamard operators

Write k=1+π and take the A-basis with columns
```
[v w] = π⁻³ [[1,−k],[k,1]].
```
Its K-valued dot-product Gram is (k/π³) I, since 1+k²=π³ k. The trace Gram on each pair (v,πv) or (w,πw) is [[1,1],[1,2]]. Thus (v,(π−1)v,w,(π−1)w) is a Z-orthonormal basis. In it, set
```
H = [[1,1],[1,−1]].
```
Left π is X=I₂⊗H. On the rational sheets right π is diag(π,−π); conjugating by the displayed A-basis gives the constant coefficient matrix −H on the two A-basis columns. Hence on the Z-orthonormal basis right π is Y=−H⊗I₂. Their squares are 2I and they commute. Modulo 2, right π has two-dimensional image, and after taking its cokernel left π has one nonzero nilpotent block of order two. This is the graph of Frobenius on A/2: a free left copy of A/2 with right π acting as zero.

For any lattice in the stated class, the positive trace-self-dual metric is integrally isometric to the ordinary Euclidean Z⁴ lattice. In dimensions 1 through 4 the radius-√2 ball has volume strictly greater than 2 to the power of the dimension. Minkowski's convex-body bound (or the translate-overlap proof on half the ball) gives a vector of squared norm less than 2. Integrality forces norm one, so the vector splits off orthogonally over Z. Induct on the remaining unimodular lattice. This is why the search below is global over the prescribed metric, not a restriction to lattices inside a normalization interval.

## Exact finite classification

In an orthonormal integral basis the two π matrices are symmetric integral, commute, and square to 2I. Each row has exactly two nonzero entries, both ±1. The involution XY/2 distinguishes the two generic sheets. Its eigenspaces are stable under X and thus have even rational dimension. Both sheets occur exactly when its trace is zero.

At 2 the graph condition is equivalent to rank 2 for Y mod 2 and rank 3 for the column span of X and Y together. Indeed the cokernel of Y then has dimension two, and X induces rank one on it because X preserves im(Y). Conversely any Frobenius graph quotient factors through this cokernel, since the right π acts trivially there. Y²=2I already implies its integral cokernel is killed by 2 and has size four. The replay counts 72 symmetric matrices, 576 ordered commuting pairs with the trace condition, and 192 pairs satisfying the graph test. The admissible pairs form one orbit of the 384 signed permutation matrices, with stabilizer of order two. The known actions above are admissible, so the stabilizer consists of the given ±identity and no others.

At odd primes the denominators π³ and the determinant of the basis matrix are units, so the lattice is the full normalization there. The Frobenius quotient reads the identity sheet at split primes and the conjugate sheet at inert primes. On both sheets the coordinates of v,w are units away from 2, as are the multipliers π−1. At 2, each of the four orthonormal basis vectors maps to a generator: after quotienting right π, it has a nonzero image modulo left π. This also holds for their negatives. As the only global isometries are ±identity, the eight vectors split into four marked isometry classes.

The dyadic basis repairs the odd-discriminant [polarized rank comparison](https://github.com/eliottcassidy2000/math/commit/b8816c9fb430ac9de25e889e4cd8eb53d82869a9) in a different normalization. [Session 137's exact context signatures](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session137_overnight_proof_frontiers_20261102/SYNTHESIS.md) suggest retaining a marked slot rather than mistaking the quotient for the entire carrier. Here the finite matrix orbit is an isometry classification, while the four marks distinguish lifts with the same unmarked lattice and the same graph-bimodule type.

## Exact replay

Run as a JavaScript function body. The row test is necessary and sufficient for a symmetric matrix to square to 2I. Since the matrices are symmetric, concatenating their rows computes the same span as concatenating their columns.

```js
const n=4,rows=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let a of [-1,1])for(let b of [-1,1]){
 let r=Array(n).fill(0);r[i]=a;r[j]=b;rows.push(r);
}
const S=[];
function recur(M){
 let i=M.length;if(i===n){S.push(M);return;}
 for(let r of rows)if(M.every((s,j)=>s[i]===r[j]&&s.reduce((a,x,k)=>a+x*r[k],0)===0))recur([...M,r]);
}
recur([]);
const flatten=M=>M.flat().join(",");
function G(A,B){return A.map(r=>A.map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));}
function rk(columns){let bas=Array(n).fill(0),i=0;for(let c of columns){
 let v=c.reduce((s,x,j)=>s|((x&1)<<j),0);
 while(v){let k=31-Math.clz32(v);if(bas[k])v^=bas[k];else{bas[k]=v;i++;break;}}
}return i;}
function* perm(P){if(!P.length)yield [];else for(let a of P)for(let b of perm(P.filter(x=>x!==a)))yield [a,...b];}
const signed=[];
for(let p of perm([0,1,2,3]))for(let f=0;f<16;f++){
 const s=p.map((_,i)=>f>>i&1?-1:1);
 signed.push({p,s});
}
const seen=new Set,orbits=[];let admiss=0,split=0;
for(let X of S)for(let Y of S){
 const XY=G(X,Y);
 if( flatten(XY)!==flatten(G(Y,X)) || XY.reduce((s,r,i)=>s+r[i],0))continue;
 split++;
 if(rk([...X,...Y])!==3 || rk(Y)!==2)continue;
 admiss++;
 const key=flatten(X)+":"+flatten(Y);
 if(seen.has(key))continue;
 let orb=new Set,stabil=0;
 for(let {p,s} of signed){const f=M=>M.map((_,i)=>M.map((_,j)=>s[i]*s[j]*M[p[i]][p[j]]));
 const k=flatten(f(X))+":"+flatten(f(Y));orb.add(k);seen.add(k);if(k===key)stabil++;
 }
 orbits.push({X,Y,orbit:orb.size,stabil});
}
return {matrices:S.length,split,admiss,orbits};
```
