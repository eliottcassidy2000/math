# Universal fixed pair banks: exact obstruction and smallest orders

For n distinct labeled points on a circle of known total length one, each query gives the shorter circular distance of a named pair, as in the [dark-energy pair-jet setting](./tournament-clock-second-jet-recovers-marked-energy-circle.md). The [generic n-read theorem](./littlewood-dark-energy-circle-generic-n-pair-reconstruction.md) is not a universal guarantee. Here is an exact combinatorial test for any fixed graph of queries.

**Grid obstruction.** A graph fails to reconstruct some labeled circle up to rotation and reflection if and only if there are two partitions of its vertex set, each with at least two blocks, such that:

1. Every query edge has both ends in the same block of at least one partition;
2. The intersection of any block from the first partition with any block from the second contains at most two vertices.

For two ambiguous labeled embeddings with coordinates x_i,y_i mod 1, form u_i=x_i+y_i and v_i=x_i−y_i mod 1. Equal queried distances say exactly that u_i=u_j or v_i=v_j on each query edge. A constant u or v would make the two embeddings globally congruent. A grid cell fixes u,v and hence supplies at most two possible x values, since 2x=u+v. This proves necessity. Conversely choose small generic real labels for the blocks, separately in each partition, and assign x=(u+v)/2, y=(u−v)/2. In doubly occupied cells add 1/2 to both coordinates for the second vertex. These preserve u,v modulo one, and generic choices avoid all other coincidences. The two nonconstant partitions prevent a global isometry, and every queried distance agrees.

In particular 3-vertex connectivity alone is not enough. For K_(3,3), put one shore into the diagonal cells of a 2-by-2 grid, two in one cell and one in the other. Put the other shore into the two off-diagonal cells with the same multiplicities. Each queried pair shares a row or column.

## Small exact census

The test enumerates partition pairs, marks the union of their two within-block edge sets when each cell has size at most two, then marks every subgraph of that union as bad.

| Labels n | Fewest universal fixed queries | Number of labeled banks attaining it |
| ---: | ---: | ---: |
| 3 | 3 | 1 |
| 4 | 6 | 1 |
| 5 | 8 | 15 |
| 6 | 10 | 72 |
| 7 | 12 | 420 |

Thus the familiar anchor-first fixed budget 2n−2 is already optimal among arbitrary fixed banks for n=4,5,6,7. The general n lower bound and adaptive worst-case count are not claimed. This is a circle distance-oracle statement, with no assumption that every possible coordinate list is realized by a particular mass parametrization.

```js
function run(n){const PS=[];function rec(A,k){if(A.length===n){if(k>1)PS.push(A);return;}for(let i=0;i<=k;i++)rec(A.concat(i),Math.max(k,i+1));}rec([0],1);const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);const bad=new Uint8Array(2**E.length);
const G=PS.map(a=>{let m=0;E.forEach(([i,j],e)=>{if(a[i]===a[j])m|=1<<e;});return [a,m]});
for(let i=0;i<G.length;i++)for(let j=i;j<G.length;j++){const [a,x]=G[i],[b,y]=G[j];let z=x&y;if(z){let C=Array(n).fill(0);let ok=true;E.forEach(([u,v],e)=>{if(z>>e&1&&(++C[u]>=2||++C[v]>=2))ok=false;});if(!ok)continue;}bad[x|y]=1;}
for(let i=0;i<E.length;i++){const b=1<<i;for(let j=0;j<bad.length;j+=2*b)for(let k=0;k<b;k++)bad[j+k]|=bad[j+k+b];}
let m=E.length+1,ct=0,eg;for(let i=0;i<bad.length;i++)if(!bad[i]){let s=0;for(let j=i;j;j&=j-1)s++;if(s<m){m=s;ct=0;eg=E.filter((_,j)=>i>>j&1);}if(s===m)ct++;}return{n,m,ct,eg};}
console.log([3,4,5,6,7].map(run));
```
