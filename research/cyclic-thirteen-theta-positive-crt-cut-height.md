# One of the three cyclic-13 theta supports admits a positive integral lift

Take [Euler's three minimal mod-81 continuations](https://github.com/eliottcassidy2000/math/blob/2ee792a49cb5cbdf2c487f45527e0e2f0da0eab2/research/cyclic-thirteen-anchored-theta-optimal-three-persistent-supports.md), in A4, A5, A6 order. Keep the same marked support, same mod-81 correction and same original tournament arrows. Off support the entries remain ±1. Require exact zero row sums. At 13 retain the original table mod 13 and ask for a rank-ten pivot with zero Schur complement modulo 13^k. We do **not** pin a particular 13-adic witness past the first digit.

## The directed test

Orient each edited edge by its **original** arrow. Its new weight must be an integer ≥1, so the increment is ≥0. The zero-score condition says these increments form a nonnegative integral circulation. Since all sixteen positions in each continuation are actually edited modulo 81, each of its arrows must appear in a directed cycle: sum divergence over a source component of the condensation DAG, then remove it, or decompose a nonnegative circulation into directed cycles. A4 violates this on five arcs and A6 on nine. Neither admits this lift at any of the requested precisions, irrespective of height. A5 has no noncyclic support edge. Every edge lies on a directed cycle; their sum gives a strictly positive integer circulation.

More generally, if an exact-score integer CRT lift exists on a support with all arcs cyclic, adding enough common-modulus copies of that strictly positive circulation retains every prescribed local digit and restores all real signs. Euler's CRT theorem therefore supplies sign-preserving A5 lifts at *every finite pair of precisions* even though his particular rational representatives need not retain the signs. The fixed graph yields height O(3^a·13^b): take bounded representatives of chord coefficients, repair on tree edges by elimination, then add a bounded number of copies of the common modulus times a positive circulation. This is not a unit-scale height bound or one rational rank-six table satisfying the 13-adic rank-ten requirement at all orders.

## Exact heights at the first three 13-adic depths

For A5 with mod-81 fixed, the least maximum absolute entry is **1,678 / 2,731 / 4,018** at mod 13, 169, 2,197 respectively. This optimizes all allowed 13-adic lifts, not only the pinned 13-adic triangle. The numbers of minimizing integer tables are 1, 2, 1. At 2,197 the unique optimizing weights in the oriented edge order of the code are 40, 352, 3706, 4018, 2965, 2965, 1171, 1093, 79, 469, 3394, 3433, 820, 79, 3784, 2926.

To obtain a signed lift at height H, write each increment in original orientation as its CRT residue r in [0,1052] plus 1053 times a nonnegative integer z. The upper bound on z is floor((H−1−r)/1053). The divergence of z is minus div(r)/1053. Equivalently all cuts need outgoing capacity at least their total demand, by integral max flow. At height 1,677 the cut {2,8,9,10,11} requires one outgoing unit; both eligible outgoing edges have capacity zero. The tree elimination in the replay uses the seven chord variables as the only free integers; the tree solution is forced, including the demand at the final root.

Since exact zero scores determine the last row and column from the first twelve, the 13-adic test reduces to vanishing of the last skew entry after peeling off five unit symplectic pivots on those twelve. The fixed residue mod 13 has rank ten (equivalently the elimination has ten unit directions). Every peeling step is an invertible congruence over the residue ring. Comparing H−1 and H in each row proves minimum by monotonicity; the replay counts the tables before and after the final rank test.

```js
const S=[[[4,0],[0,9],[10,0],[0,11],[1,4],[6,1],[1,9],[11,1],[2,5],[2,10],[2,11],[4,11],[10,5],[12,6],[11,9],[9,12]],[[4,0],[0,8],[0,9],[10,0],[1,4],[6,1],[8,2],[2,10],[2,11],[6,4],[4,12],[12,6],[12,8],[11,9],[9,12],[12,10]],[[2,0],[4,0],[0,9],[10,0],[3,1],[1,4],[6,1],[2,9],[2,10],[2,11],[3,6],[6,4],[10,4],[12,6],[11,9],[9,12]]];
const E=S[1], r=[39,351,546,858,858,858,117,39,78,468,234,273,819,78,624,819], M=1053, demand=[0,0,0,0,1,0,-1,0,1,0,0,0,-1];
const chord=[7,9,11,12,13,14,15], leaf=[[5,6],[4,1],[2,9],[3,10],[8,11],[6,2],[1,8],[0,0],[10,4]];
const mod=(x,p)=>(x%p+p)%p;
const A=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>i===j?0:[1,3,7,8,9,11].includes(mod(j-i,13))?1:-1));
function count(H,q){
 const U=r.map(x=>Math.floor((H-1-x)/M));let n=0,ok=0;
 const z=Array(E.length).fill(0);
 function detTest(x){
  if(q===13)return true;
  const B=A.map(a=>a.slice());
  E.forEach(([i,j],k)=>{if(i<12&&j<12){B[i][j]+=x[k];B[j][i]-=x[k];}});
  for(let k=0;k<10;k+=2){
   let j=k+1;while(j<12&&B[k][j]%13===0)j++;
   if(j===12)throw Error("unit pivot");
   if(j!==k+1){[B[j],B[k+1]]=[B[k+1],B[j]];for(const a of B)[a[j],a[k+1]]=[a[k+1],a[j]];}
   const v=mod(B[k][k+1],q);let u=1;while(v*u%q!==1)u++;
   for(let i=k+2;i<12;i++)for(let j=i+1;j<12;j++){
    B[i][j]=mod(B[i][j]+u*(B[k+1][i]*B[k][j]-B[k][i]*B[k+1][j]),q);
    B[j][i]=-B[i][j];
   }
  }return B[10][11]===0;
 }
 function go(k,d){
  if(k<chord.length){
   const e=chord[k],[i,j]=E[e];
   for(let a=0;a<=U[e];a++){z[e]=a;const b=d.slice();b[i]-=a;b[j]+=a;go(k+1,b);}
   return;
  }
  const b=d.slice();
  for(const [e,v] of leaf){
   const [i,j]=E[e], a=i===v?b[v]:-b[v];
   if(a<0||a>U[e])return;
   z[e]=a;b[i]-=a;b[j]+=a;
  }
  if(b.some(Boolean))return;
  n++;if(detTest(z.map((a,i)=>r[i]+M*a)))ok++;
 }
 if(U.every(a=>a>=0))go(0,demand);
 return [n,ok];
}
if(S.map(F=>F.filter(([i,j])=>{const T=new Set([j]);for(const a of T)for(const [u,v] of F)if(a===u)T.add(v);return !T.has(i);}).length).join()!=="5,0,9")throw Error("directed support");
for(const [H,q,a,b] of [[1677,13,0,0],[1678,13,1,1],[2730,169,9,0],[2731,169,33,2],[4017,2197,304,0],[4018,2197,393,1]])if(count(H,q).join()!==[a,b].join())throw Error("height "+H);
```
