# Short symmetric Boolean crown presentations via graph adjacency

The [balanced Boolean insertion with reciprocal unit repair](https://github.com/eliottcassidy2000/math/blob/1f7f9c7129ced3fba0876bc4b476afebde4ff4e0/research/gilbreath-crown-reciprocal-charge-law-torsion-free-matrix-universality.md) accepts any binary block, but a symmetric *loopless* edit requires that block itself be symmetric with zero diagonal. The weighted slab universality does not give that constraint. Here is an explicit construction: every cyclic group of order d≥2 has a **simple undirected graph adjacency presentation** on at most 4 bitlength(d)+20 vertices. Its adjacency matrix has one nonunit Smith factor d and all other factors units. Consequently a three-color balanced crown can install any finite abelian torsion group G using only symmetric, off-diagonal Boolean edits with **K=O(sqrt(log |G|))** sites, after the same reciprocal repair. This is an algebraic edit of a finite tensor. The graph group is the adjacency cokernel (also called a Smith group), not the Laplacian critical group.

## Path count with a prescribed sign

For integer n≠0 and L=bitlength(|n|), build a DAG on a source s, ordered vertices v_0,...,v_(L−1), and a sink t. Give each v_i an incoming arc from s and from all earlier v_j. Then exactly 2^i paths go from s to v_i. Connect v_i to t iff the i-th bit of |n| is one. There are exactly |n| source-to-sink paths.

To make all their lengths even without introducing one vertex per arc, split each non-sink vertex into an entry and a shared exit: every original outgoing arc now goes entry → exit → original destination. This doubles every path length and uses no more than 2L+3 vertices. If n<0 append one arc after the sink and move the sink to its new endpoint; now every path length is odd. Let U=I+A_DAG in a topological ordering. It is integrally unimodular, and the finite inverse expansion I−A_DAG+A_DAG²−... reads exactly n in entry (s,t). For n=0 use two isolated vertices with s≠t.

## From a directed path count to a simple undirected graph

Take the symmetric binary block
```
C(U) = [[0,U],[U^T,0]].
```
It is loopless and unimodular. A new border vertex attached to t on the first shore and s on the second has vector c with `c^T C(U)^(-1)c=2n`. Clearing this block by an integral shear leaves the scalar −2n at the border.

- For even d use n=d/2 and one such border. The Schur complement is [−d].
- For odd d use two disjoint such blocks, n_1=1 and n_2=(d+1)/4 if d≡3 mod 4 or n_2=(1−d)/4 if d≡1 mod 4. Join the two border vertices by one ordinary edge. Clearing both unimodular blocks leaves `[[-2,1],[1,-2n_2]]`. Its determinant is 4n_2−1=±d. The off-diagonal unit forces Smith factors 1,d.

There are no loops in either construction, including the odd case. Every cyclic direct factor of G can now use a disjoint component. The total number b of adjacency vertices is O(log |G|). This is an explicit upper bound, not a claim about the smallest possible graph.

## Install the graph without retaining the old crown torsion

For K=2h≥4 the cited rectangular theorem gives a symmetric all-one balanced bank of size binom(h+2,2)−4, while the separate reciprocal edit makes the visible core unimodular. Choose h so that this bank size is ≥b and turn off the entries of the graph adjacency matrix within that bank. The edit is symmetric and does not touch its diagonal. The repaired core splits integrally from the inserted negative adjacency matrix, whose nonunit Smith factors are exactly those of G. Choosing h=O(sqrt(b)) yields the claimed site bound.

There is also a general lower bound **within this balanced insertion architecture**. If a binary block of dimension b and rank r≤b has torsion order |G|, that order divides each nonzero r-minor and is therefore at most r^(r/2) by Hadamard's inequality. Thus b log b≥2 log|G| and K=Ω(sqrt(log|G|/log log|G|)) as |G| grows. This does not exclude smaller realizations by other edits to the full crown.

Replay below verifies symmetry, binary entries, zero diagonal and determinant magnitude for d=2,…,100; the Schur calculation proves cyclicity without relying on those determinant checks.

```js
// Run this body inside a function.
function gadget(n){
 let s=0,L=(n<0n?-n:n).toString(2).length,arcs=[],t=L+1,V=t+1;const abs=n<0n?-n:n;
 for(let i=0;i<L;i++){let v=i+1;for(let j=0;j<v;j++)arcs.push([j,v]);if(abs>>BigInt(i)&1n)arcs.push([v,t]);}
 let E=[];for(let i=0;i<t;i++){const J=arcs.filter(([a])=>a===i);if(J.length){let mid=V++;E.push([i,mid]);for(let [,b]of J)E.push([mid,b]);}}
 if(n<0n)E.push([t,V++]),t=V-1;
 let U=Array.from({length:V},(_,i)=>Array.from({length:V},(_,j)=>+(i===j)));for(let[i,j]of E)U[i][j]=1;
 return {U,s,t};
}
function make(d){
 let D=d%2===0?[BigInt(d/2)]:[1n,BigInt(d%4===3?(d+1)/4:(1-d)/4)],G=D.map(gadget),n=G.reduce((w,g)=>w+2*g.U.length,0),M=Array.from({length:n+G.length},()=>Array(n+G.length).fill(0));
 let a=0;for(let [i,{U,s,t}]of G.entries()){
 let k=U.length;for(let x=0;x<k;x++)for(let y=0;y<k;y++)M[a+x][a+k+y]=M[a+k+y][a+x]=U[x][y];
 for(let x of [a+t,a+k+s])M[n+i][x]=M[x][n+i]=1;a+=2*k;
 }if(G.length===2)M[n][n+1]=M[n+1][n]=1;return M;
}
function det(M){let A=M.map(r=>r.map(BigInt)),n=A.length,p=1n,z=1n;for(let i=0;i<n-1;i++){
 let j=i;while(j<n&&!A[j][i])j++;if(j===n)return 0n;if(j!==i){[A[i],A[j]]=[A[j],A[i]];z=-z;}
 let q=A[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++)A[j][k]=(q*A[j][k]-A[j][i]*A[i][k])/p;A[j][i]=0n;}p=q;
}return z*A[n-1][n-1];}
for(let d=2;d<=100;d++){let M=make(d);if(M.some((r,i)=>r[i]||r.some((x,j)=>x!==M[j][i]||x!==0&&x!==1)))throw Error('graph');
 let v=det(M);if(v!==BigInt(d)&&v!==-BigInt(d))throw Error('det '+d);}
return true;
```
