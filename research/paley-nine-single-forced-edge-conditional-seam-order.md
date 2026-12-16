# A single named repair edge gives two ordered Petersen seam laws

Let X_i count the crossings of the Petersen seam i in a uniform spanning tree of KG(6,2), as in the [joint seam census](https://github.com/eliottcassidy2000/math/blob/50db8b537a08e9bb54441b57de7f3535c440b65b/research/paley-nine-six-petersen-seam-exact-integer-support.md). Condition on one named switch e being present. At a fixed seam the conditional law only depends on one bit: does i belong to the unused duad of e? The two cases are **strictly ordered by likelihood ratio**; an internal edge always tilts the seam count downward relative to the law for a forced crossing edge.

At X_i=5,6,…,14 the exact tree counts are:
```
internal: 9331200, 78796800, 283046400, 562982400, 675864000,
          499996800, 222199200, 54237600, 5576850, 0
crossing: 2592000, 29548800, 141523200, 375321600, 608277600,
          624996000, 407365200, 162712800, 36249525, 3444525
```
Both sum to 2,392,031,250 (edge transitivity). The successive ratios of the internal row to the crossing row are (18/5,8/3,2,3/2,10/9,4/5,6/11,1/3,2/13,0), strictly decreasing, which certifies the order by cross multiplication. The respective means are 311/35 and 669/70, differing by 47/70. For a random marked tree edge, its internal/crossing flag thus has a monotone posterior from the seam count: high counts shift evidence toward crossing. It is not a complete read of the named gluing.

## Exact proof by removing one edge

Give every crossing edge weight z and every internal edge weight 1. The coefficient of z^k in its matrix-tree determinant counts trees with k crossings. Subtract the same determinant with the named edge deleted to retain exactly the trees containing it. The stabilizer of the coordinate label acts transitively on internal edges and separately on crossing edges, so these two differences exhaust every case. Use integer evaluation at 2^33 to read each coefficient separately: the total count 7,688,671,875 is smaller than the base, so there is no carry. For the final comparison use the exact coefficient arrays, not numerical determinant approximations.

```js
const V=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push((1<<i)|(1<<j));
const E=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(V[i]&V[j]))E.push([i,j,63^(V[i]|V[j])]);
function det(removed){
 const L=Array.from({length:14},()=>Array(14).fill(0n)),B=1n<<33n;
 for(const [i,j,u] of E)if(i!==removed[0]||j!==removed[1]){
 let w=u&1?1n:B;
 if(i<14)L[i][i]+=w;if(j<14)L[j][j]+=w;
 if(j<14){L[i][j]-=w;L[j][i]-=w;}
 }
 let d=1n;
 for(let k=0;k<13;k++){for(let i=k+1;i<14;i++)for(let j=k+1;j<14;j++)L[i][j]=(L[i][j]*L[k][k]-L[i][k]*L[k][j])/d;d=L[k][k];}
 return L[13][13];
}

const t=det([-1,-1]),rows=[];
for(let u of [1,0]){
 const [i,j]=E.find(e=>Boolean(e[2]&1)===Boolean(u)),d=t-det([i,j]);
 rows.push(Array.from({length:10},(_,k)=>Number((d>>BigInt(33*(k+5)))&((1n<<33n)-1n))));
}
const [P,Q]=rows;
if(P.reduce((s,x)=>s+x)!==2392031250||Q.reduce((s,x)=>s+x)!==2392031250||
   P.some((p,i)=>i>0&&P[i-1]*Q[i]<=p*Q[i-1]))throw Error('likelihood');

```
