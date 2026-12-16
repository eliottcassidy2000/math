# Hoffman–Singleton incidence deletion without shifted Gram elimination

For the [literal nonaffine matching](https://github.com/eliottcassidy2000/math/blob/c5c50783baa38504f3a229d6d2f8ec9e17fab5c3/research/hoffman-singleton-nonaffine-matching-expansion.md), a **tenth closed-walk moment** already separates it from even the nonaffine slope-only chart. A ninth moment suffices for the weaker threshold 9, already below the affine squared norm (sqrt(5)+1)^2. A longer moment recovers the exact reported upper bracket 7.84 without any shifted-matrix elimination; a small signed vector gives the lower bracket 7.83.

Let B be the 25×25 biadjacency after deleting that matching, and G=BBᵀ. All row and column sums of B are four, so G has constant eigenvalue 16. On the mean-zero space G is positive semidefinite. The integer matrix K=25G−16J is zero on constants and is 25G on the other eigenvectors. Thus if tr(K^m)<(25s)^m, every nonconstant squared singular value is below s. Counting powers of K is equivalent to counting alternating closed walks of length 2m in the bipartite graph, then subtracting the constant-mode contribution 16^m and scaling by 25^m. The tenth moment certifies s=879/100, and nine squarings certify s=196/25 at m=512.

For the lower bracket use the signed point weight vector v in the replay. It is mean zero, and ||Bᵀv||²/||v||²=19596/2502>783/100. Its numerator has an elementary contact interpretation: diagonal terms are 4||v||² and each pair of points sharing a retained line contributes twice its signed weight product. No pair shares more than one line, by the incidence equation. This is the signed-polarization read from the [Moore cut discussion](https://github.com/eliottcassidy2000/math/blob/bde68e6031c36817771e5e8fca504b1465681a45/research/ramanujan-moore57-both-complementary-factors-expand.md), applied on the point codegree graph instead of the original point–line edges. The signed certificate is used for the *lower* eigenvalue bound; the trace moment supplies the upper bound. It is not a guarantee that this matching is optimal.

```js
const p=[5,21,7,3,9,0,22,23,11,20,8,1,13,17,18,16,24,2,12,15,6,19,14,10,4];
const B=Array.from({length:25},(_,i)=>Array.from({length:25},(_,j)=>i%5===((i/5|0)*(j/5|0)+j%5)%5&&j!==p[i]?1:0));
if(new Set(p).size!==25 || p.some((j,i)=>i%5!==((i/5|0)*(j/5|0)+j%5)%5))throw Error('invalid deletion');
const G=B.map(a=>B.map(b=>a.reduce((s,x,k)=>s+x*b[k],0)));
const K=G.map(row=>row.map(x=>BigInt(25*x-16)));
const times=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((sum,x,k)=>sum+x*B[k][j],0n)));
const trace=A=>A.reduce((s,row,i)=>s+row[i],0n);
let A=K;
for(let m=1;m<10;m++) A=times(A,K);
if(trace(A)*4n**10n>=879n**10n)throw Error('slope-only separation');
A=K;
for(let k=0;k<9;k++)A=times(A,A);
if(trace(A)>=196n**512n)throw Error('sharp upper bracket');
const v=[6,1,-15,-14,18,-16,6,8,12,-10,6,-13,2,18,5,10,-12,-4,9,0,1,4,-10,-2,-10];
const norm=v.reduce((s,x)=>s+x*x,0), q=v.reduce((s,x,i)=>s+G[i].reduce((t,g,j)=>t+x*g*v[j],0),0);
if(v.reduce((s,x)=>s+x,0)!==0 || norm!==2502 || q!==19596 || 100*q<=783*norm)
 throw Error('signed contrast');

```

The [older duad matching-design archive](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/05-knowledge/results/moore_58_matching_design_build_or_obstruct_20261204/RESULT.md) uses a codegree operator to discard invalid supports while retaining labeled pair incidences. Here the codegree relation gives a directly checkable signed Rayleigh witness; the unlabeled degree alone could not distinguish the two deletions. The exact adaptive budget on the actual Hoffman–Singleton graph is unchanged.
