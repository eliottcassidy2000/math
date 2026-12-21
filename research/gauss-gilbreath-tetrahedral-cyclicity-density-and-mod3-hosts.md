# The tetrahedral cyclicity density is exactly 1/zeta(3)

The [tetrahedral thin shore](https://github.com/eliottcassidy2000/math/blob/4ba5fa402fb3bcf220de250777591674926c05cd/research/gauss-gilbreath-four-color-shore-tetrahedral-law.md) gives weighted K4 Laplacians. Its cyclicity gate can be solved exactly at every prime. The local probability fails to distinguish the total weight at odd primes, even though nonsingularity does distinguish it. Modulo two the total weight matters for cyclicity itself. This extends the [binary local census](https://github.com/eliottcassidy2000/math/blob/119cddc7da71e1311f384089802d0cb7043aae51/research/hardy-gilbreath-cyclic-weight-parity-local-factors.md).

Ground one vertex. The six edge weights are integral coordinates on all symmetric 3×3 matrices A: the three internal edges give the off-diagonal entries and the three ground weights independently complete the diagonal. Total weight becomes l(A)=tr(A)+Σ_(i<j) A_ij. The cokernel is cyclic at p iff rank is at least two.

## Full odd-prime rank law

Fix an odd prime p and total s in F_p. Each slice l(A)=s contains p^5 matrices. For rank 1 write A=λ vvᵀ on each projective line [v], with λ≠0 and a chosen representative v. Then l(A)=λq(v) for the nondegenerate ternary quadratic form q(v)=vᵀ(I+J)v/2; the eigenvalue calculation gives determinant 1/2 over the integers localized away from 2. A nonsingular projective ternary quadric over an odd finite field has p+1 points: diagonalize, obtain a rational point using the intersection of two sets of (p+1)/2 square values, and project from that point along the p+1 lines through it (the tangent returns the point itself). Consequently the rank-one counts are p²−1 on the zero slice and p² on each nonzero slice. Adding the zero matrix on the zero slice makes the failure count exactly p² on *every* slice.

For an independent check and the full table, count projective kernel lines. Fixing a kernel line leaves a three-dimensional space of symmetric matrices; the weight functional is nonzero on it because q cannot vanish identically on a two-dimensional subspace (a totally isotropic subspace of a nondegenerate ternary form has dimension at most one). Each line thus contributes p² matrices to each total slice. Subtract the rank-zero and rank-one contributions, which contribute respectively p²+p+1 and p+1 kernel lines per matrix. This yields:

| Total s | rank 0 | rank 1 | rank 2 | rank 3 |
| --- | ---: | ---: | ---: | ---: |
| 0 | 1 | p²−1 | p⁴−p² | p⁵−p⁴ |
| nonzero | 0 | p² | p⁴ | p⁵−p⁴−p² |

Thus 1−p⁻³ pass the cyclicity gate on each slice, while rank 3 is a different statistic. At p=2 the rank-one matrices are exactly vvᵀ for the seven nonzero vectors. Their total is parity of k+binom(k,2) where k=|v|, so only 111 is an even-total rank-one failure. Add the zero matrix: 30/32 pass on even total and 26/32 on odd total.

## Global weight-box density

For unconditioned positive integer weights in any dilated full-dimensional box, the cyclic proportion is **1/ζ(3)**. With total even it is **15/(14ζ(3))**, and with total odd **13/(14ζ(3))**. One can additionally prescribe any fixed congruences on the total at odd primes without changing the corresponding limit. These statements are about integer weights, not tuples of primes.

For a finite set of primes the product follows from the weight-coordinate isomorphism, CRT and asymptotic uniformity of each congruence class in the box. The large-prime tail tends to zero by the same geometric-sieve argument as in [the weighted-core cyclicity theorem](https://github.com/eliottcassidy2000/math/blob/f4da8612a9ec1e1417050d1e00813038fcc2242b/research/weil-gilbreath-cyclic-leading-optima-rank-one-weighted-cores.md): the rational rank≤1 variety here has dimension 3 in dimension 6, hence codimension 3. Conditioning on a fixed congruence of the total has positive density, so the unconditional upper bound on the bad-prime tail divided by that density still vanishes. This does not claim a tail estimate uniform in a growing modulus or for weights forced onto a single exact-total slice.

## The next local factor for the leading hosts

Here are the exact counts passing the mod-3 gate conditional on total weight residue. Negating all edge weights interchanges residues 1 and 2, preserving rank. The denominator is 3^(E−1) in each column.

| Graph | E | total 0 | total 1 or 2 |
| --- | ---: | ---: | ---: |
| K4 | 6 | 234 | 234 |
| K5 minus edge | 9 | 6246 | 6237 |
| Octahedron | 12 | 168552 | 168507 |
| Pentagonal bipyramid | 15 | 4521456 | 4518918 |
| K_(3,3,1) | 15 | 4509540 | 4513374 |
| I_3 joined to P_4 | 15 | 4517532 | 4521366 |

Among the seven-label hosts the pentagonal bipyramid wins this gate at residue 0, but loses to I_3+P_4 at residues 1 and 2. Combining with Hardy's mod-2 factor by CRT, the pentagonal bipyramid wins on each **even** class mod 6 and I_3+P_4 wins on each **odd** class. Both comparisons concern the local label matrices only, not the physical cotree compatibility of nonplanar hosts.

Exact replay uses integer row encodings for ternary Gaussian elimination:
```js
function census3(n,E){
 const d=n-1,P=Array.from({length:d},(_,i)=>3**i),N=3**d;
 const dig=Array.from({length:d},(_,j)=>new Uint8Array(N)),neg=new Uint16Array(N),add=new Uint16Array(N*N);
 for(let x=0;x<N;x++)for(let i=0;i<d;i++){let a=Math.floor(x/P[i])%3;dig[i][x]=a;neg[x]+=a?P[i]*(3-a):0}
 for(let x=0;x<N;x++)for(let y=0;y<N;y++){let z=0;for(let j=0;j<d;j++)z+=P[j]*((dig[j][x]+dig[j][y])%3);add[x*N+y]=z}
 const inputs=E.map(([u,v])=>[u,v,(u<d?P[u]:0)+(v<d?2*P[v]:0)]);
 const A=new Uint16Array(d),B=new Uint16Array(d),R=Array.from({length:3},()=>Array(d+1).fill(0));
 function ge(sum){
  B.set(A);let r=0;
  for(let j=0;j<d;j++){
   const dd=dig[j];let k=r;while(k<d&&!dd[B[k]])k++;if(k===d)continue;
   let q=B[k];B[k]=B[r];B[r]=q;let q0=dd[q]===1?neg[q]:q,q1=neg[q0];
   for(let i=r+1;i<d;i++){let a=B[i],v=dd[a];if(v)B[i]=add[a*N+(v===1?q0:q1)]}
   r++;
  }
  R[sum%3][r]++;
 }
 function dfs(k,s){if(k===inputs.length){ge(s);return}
  const [u,v,w]=inputs[k],z=neg[w],a=u<d?A[u]:0,b=v<d?A[v]:0;
  dfs(k+1,s);
  if(u<d)A[u]=add[a*N+w];if(v<d)A[v]=add[b*N+z];dfs(k+1,s+1);
  if(u<d)A[u]=add[a*N+z];if(v<d)A[v]=add[b*N+w];dfs(k+1,s+2);
  if(u<d)A[u]=a;if(v<d)A[v]=b;
 }
 dfs(0,0);return R;
}
function edges(a,b){const E=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)E.push([i,a+j]);return E;}
function bipyr(n){return [...Array.from({length:n},(_,i)=>[i,(i+1)%n]),...Array.from({length:n},(_,i)=>[i,n]),...Array.from({length:n},(_,i)=>[i,n+1])];}
const K4=Array.from({length:4},(_,i)=>Array.from({length:i},(_,j)=>[i,j])).flat(),K5m=Array.from({length:5},(_,i)=>Array.from({length:i},(_,j)=>[i,j])).flat().filter(([i,j])=>i!==4||j!==3);
const graphs=[["K4",4,K4],["K5-e",5,K5m],["octahedron",6,bipyr(4)],["pentagonal",7,bipyr(5)],["K331",7,[...edges(3,3),...Array.from({length:6},(_,i)=>[i,6])]],["I3+P4",7,[...edges(3,4),[3,4],[4,5],[5,6]]]];

for(const [name,n,E] of graphs) {
 const R=census3(n,E);
 console.log(name,R.map(a=>a[n-1]+a[n-2]));
}
```
