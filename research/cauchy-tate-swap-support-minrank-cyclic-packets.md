# A directed support menu turns approximate exchange into exact minrank

[Gauss's monotone flag](https://github.com/eliottcassidy2000/math/blob/a48b05321719e7ef72ee86b1e88b3850d222a245/research/gauss-tate-swap-sharp-rank-distance-monotone-collars.md) gives an exact ordinary-rank bound by protecting a triangular minor. Here allowing one directed cycle can substantially lower the error. This is a restricted final-operator model, not an implementation by arbitrary changing blocks and not a substitute for the Tate manuscript's general exchange bound.

## Eliminate the unconstrained pairs

Let V be a direct sum of named blocks V_i. A directed allowed relation A(i,j), including all loops, means the final operator X may send V_i tensor V into V_j tensor V. On the missing ordered pairs (i,j) where A(i,j) is false, put W_ij=V_i tensor V_j. Work with L=I−SX, with S the swap; its rank is the ordinary rank of S−X. An L block from input (i,j) to output (k,l) is forced to its identity value if A(i,l) is false; otherwise it is arbitrary. Thus the principal block on the W_ij of missing pairs fits the following minrank problem:
- every diagonal block is identity;
- a block from missing pair (i,j) to missing pair (k,l) must be zero unless A(i,l) is true.

Its minimum rank is **exactly** the best global rank error. Restriction gives the lower bound. Conversely, extend any fitting matrix by zero rows and columns on the pairs not missing. All forced off-diagonal zeros still hold, and the diagonal on a nonmissing pair is free, so the extension is legal. This is a literal reduction to directed block minrank: the graph of legal coherences matters, not simply the number of missing moves.

## Ordinal packets, including directed triangles

Partition the names into ordered packets. Between different packets allow exactly the moves from a later to an earlier packet. Inside a packet let the relation be arbitrary, and write D_a for its total dimension. Then the exact rank error is the sum of the within-packet minranks plus `sum_(a<b) D_a D_b`.

To prove it, order the missing pairs by the packet of their first index. A free block from (i,j) to (k,l) requires packet(i)>=packet(l)>=packet(k), the second inequality because (k,l) is missing. The matrix is triangular in those packets. In a tie, a cross-packet target with l later than k cannot receive a free entry. The cross-packet portions of each diagonal block are therefore triangular with an identity cross-pair block and the within-packet minrank block. Projection gives the claimed sum; making all off-diagonal packet blocks zero attains it.

For a cyclic triangle packet, allow loops and the three forward cycle edges, no reverse edges. The missing pairs correspond to the three reverse edges. The off-diagonal blocks on its missing-pair space are all free. Hence its within-packet minimum is exactly
```
max(d_0*d_1, d_1*d_2, d_2*d_0).
```
Each identity diagonal is a lower bound. To attain the maximum, embed the three missing-pair spaces in a common space of the maximum dimension, and project back by left inverses; the resulting factorization meets every forced identity. In the equal scalar case this is simply the all-ones 3-by-3 fitting matrix. A single triangle of three equal blocks therefore has relative rank error **1/9**, compared to **1/3** for a monotone order of the same blocks. A packed ordered collection of many triangles still has cross-packet cost approaching one half if no packet carries a macroscopic part of the dimension.

This is a direct tournament interpretation: an ordinal sum of cyclic triangles changes the approximation cost in a named exchange model. It does not imply a result for the unmarked Chan–Pak Hamilton-path spectrum. Compare the [sharp rank-one flattening test](https://github.com/eliottcassidy2000/math/blob/4d17b90e0da9eefd69abe0b36f345db7df608044/research/cauchy-tate-exchange-marked-seam-rank-one-sharp.md): that result goes in the other direction (measuring shore-cut flattening after a small ordinary-rank error), whereas the rank here is always the ordinary error.

The following replay checks both the support constraints and attained rank over F2 for equal and unequal packets.
```js
const witness=tiers=>{
 const idx=[];for(let t=0;t<tiers.length;t++)for(let g=0;g<tiers[t].length;g++)for(let k=0;k<tiers[t][g];k++)idx.push([t,g]);
 const N=idx.length, states=[];for(let i=0;i<N;i++)for(let j=0;j<N;j++)states.push([i,j]);
 const allowed=(i,j)=>{let [a,x]=idx[i],[b,y]=idx[j];return a>b||(a===b&&(x===y||(x+1)%3===y));};
 const D=states.map(([i,j],x)=>allowed(i,j)?-1:x).filter(x=>x>=0);
 let L=states.map(()=>new Uint8Array(N*N)), labels=new Map(), groups=new Map();
 for(let x of D){let [i,j]=states[x],[a,u]=idx[i],[b,v]=idx[j];if(a!==b){L[x][x]=1;continue;}
  let key=a+","+u,rank=labels.get(key)??0;labels.set(key,rank+1);
  if(!groups.has(a+","+rank))groups.set(a+","+rank,[]);
  groups.get(a+","+rank).push(x);
 }
 for(const g of groups.values())for(const u of g)for(const v of g)L[u][v]=1;
 for(let c=0;c<N*N;c++)for(let b=0;b<N*N;b++){
  let [i,j]=states[c], [k,l]=states[b];
  if(!allowed(i,l)&&L[b][c]!==Number(b===c))throw Error("disallowed X");
 }
 let r=0;for(let j=0;j<N*N;j++){let i=L.findIndex((row,p)=>p>=r&&row[j]);if(i<0)continue;[L[i],L[r]]=[L[r],L[i]];
  for(let k=r+1;k<L.length;k++)if(L[k][j])for(let h=j;h<L.length;h++)L[k][h]^=L[r][h];r++;
 }
 let target=groups.size; for(let x of D){let [i,j]=states[x];if(idx[i][0]!==idx[j][0])target++;}
 if(target!==r)throw Error("rank");return r;
};
console.log(witness([[1,1,1]]),witness([[2,1,3]]),witness([[1],[2,1,1],[2]])); // 1 6 16
```
