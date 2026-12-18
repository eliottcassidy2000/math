# Arbitrary fixed pair banks on a weighted circle: exact criterion and small counts

The [anchor-first budget](https://github.com/eliottcassidy2000/math/blob/d93baa3de26d1fea47d809ace0421db1cd32c27a/research/riemann-dark-circle-anchor-first-reading-budget.md) leaves open whether an unrestricted fixed bank can do better. The [six-mark argument](https://github.com/eliottcassidy2000/math/blob/130f5aef5b49959156ee6885330392f1efafefd7/research/riemann-weighted-circle-six-mark-unrestricted-bank.md) rules it out at six. Here is an exact all-n **combinatorial decision criterion** and a complete census through eight labels. It works whenever a pair jet can be inverted to shorter circle distance, including the [hyperbolic log-energy ruler](https://github.com/eliottcassidy2000/math/blob/c4c5153112d27a8ff29440510d6189e8d1612b03/research/tournament-clock-hyperbolic-pair-jets-log-energy-reconstruction.md).

Let the graph G encode the queried pairs, with distinct marks. Then G fails to determine every circle placement up to rotation/reflection **iff** the vertices admit two nontrivial partitions P and Q such that

1. every queried edge lies within a block of P or within a block of Q;
2. every intersection of a P-block and a Q-block has at most two vertices.

Equivalently label the vertices by cells of a rectangular table, use at least two rows and columns, allow at most two labels per cell, and permit an edge only within a row or column. Two labels in one cell correspond to an antipodal pair, not an illegal repeated location.

## From two placements to partitions, and back

Write placements x_i,y_i in R/Z. Equality of shorter distances across an edge means y_i−y_j=±(x_i−x_j) modulo 1. So the edge preserves either u_i=y_i−x_i or v_i=y_i+x_i. Partition by equal u and equal v. If either partition is trivial the placements agree by a global rotation or reflection. An intersection cell fixes 2x_i=v_i−u_i, allowing at most two distinct marks.

Conversely assign generic real numbers U_r,V_c in a small interval to the rows and columns, distinct within each family. In cell (r,c) put

    x=(V_c−U_r)/2,    y=(V_c+U_r)/2

modulo 1, adding 1/2 to both coordinates for the second label if present. Every queried edge has the same shorter distances in the two placements. Choose the numbers away from the finitely many affine equalities giving any accidental coincidences between cells. Both placements are then injective, and neither u nor v is constant. They cannot be related by a global circle isometry. This also constructs rational counterexamples by choosing generic rational row and column numbers.

## Exact budgets through seven

| Number of labels | Minimum fixed reads | Number of labeled optimal banks |
|---:|---:|---:|
| 3 | 3 | 1 |
| 4 | 6 | 1 |
| 5 | 8 | 15 |
| 6 | 10 | 72 |
| 7 | 12 | 420 |
| 8 | 14 | 2,880 |

For n=5,6,7,8 these are exactly the wheels. The [anchor-first construction](https://github.com/eliottcassidy2000/math/blob/d93baa3de26d1fea47d809ace0421db1cd32c27a/research/riemann-dark-circle-anchor-first-reading-budget.md) shows each wheel works; their labeled counts n(n−2)!/2 already exhaust the census. In particular an unrestricted fixed bank at seven needs 12 reads, despite the [generic](https://github.com/eliottcassidy2000/math/blob/db7b257f09f7898c8cc2f9948ad8635a381225fe/research/littlewood-dark-energy-circle-generic-n-pair-reconstruction.md) seven-read result. The argument does not decide the unrestricted minimum at larger n. Parallel replays independently established the [grid criterion](https://github.com/eliottcassidy2000/math/blob/a2e461e9709a029192fcc86cc393ab4354968a00/research/littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md) and the [eight-mark minimum](https://github.com/eliottcassidy2000/math/blob/2246853cc979239501438c4be108821f4a41c094/research/riemann-dark-circle-eight-mark-fixed-bank.md); the labeled optimum count also classifies the minimizing banks.

The replay records, for every valid pair of partitions, the maximal ambiguous bank (all row-or-column edges). A downward Boolean subset transform marks every subbank ambiguous, and the remaining graphs are counted by their edge size. To check the cell-size condition it suffices to detect whether any triple has both of its consecutive pairs in the intersection of the two equivalence masks, since these are equivalence relations.

```js
function census(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const P=[];function rec(a,m){if(a.length===n){if(m>0){let mask=0;for(const [k,[i,j]] of E.entries())if(a[i]===a[j])mask|=1<<k;P.push(mask);}return;}for(let v=0;v<=m+1;v++)rec(a.concat(v),Math.max(m,v));}
 rec([0],0);
 const bad=new Uint8Array(1<<E.length);
 const triple=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)triple.push((1<<E.findIndex(e=>e[0]===i&&e[1]===j))|(1<<E.findIndex(e=>e[0]===j&&e[1]===k)));
 for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++){const s=P[i]&P[j];if(!triple.some(w=>(s&w)===w))bad[P[i]|P[j]]=1;}
 for(let k=0;k<E.length;k++){const w=1<<k;for(let v=0;v<bad.length;v+=2*w)for(let j=0;j<w;j++)bad[v+j]|=bad[v+j+w];}
 const pop=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
 let min=E.length+1,count=0,witness=0;for(let x=0;x<bad.length;x++)if(!bad[x]){const c=pop(x);if(c<min){min=c;count=0;witness=x;}if(c===min)count++;}
 return {n,min,count,witness:E.filter((_,i)=>(witness>>>i)&1)};
}
console.log(JSON.stringify([3,4,5,6,7].map(census)));
```

The eight-label run stores the Boolean subset transform in packed words (32 MiB), then counts all surviving banks. Its 2,880 optima are exactly the labeled eight-vertex wheels.

```js
function census(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const P=[];function rec(a,m){if(a.length===n){if(m>0){let mask=0;for(const [k,[i,j]] of E.entries())if(a[i]===a[j])mask|=1<<k;P.push(mask);}return;}for(let v=0;v<=m+1;v++)rec(a.concat(v),Math.max(m,v));}
 rec([0],0);
 const bad=new Uint32Array(1<<(E.length-5)); const flag=x=>{bad[x>>>5]|=1<<(x&31);};
 const triple=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)triple.push((1<<E.findIndex(e=>e[0]===i&&e[1]===j))|(1<<E.findIndex(e=>e[0]===j&&e[1]===k)));
 for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++){const s=P[i]&P[j];if(!triple.some(w=>(s&w)===w))flag(P[i]|P[j]);}
 for(let k=0;k<5;k++){const w=1<<k;let mask=0;for(let b=0;b<32;b++)if(!(b&w))mask|=1<<b;for(let v=0;v<bad.length;v++)bad[v]|=(bad[v]>>>w)&mask;}for(let k=5;k<E.length;k++){const w=1<<(k-5);for(let v=0;v<bad.length;v+=2*w)for(let j=0;j<w;j++)bad[v+j]|=bad[v+j+w];}
 const pop=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
 let min=E.length+1,count=0,witness=0;for(let v=0;v<bad.length;v++){let live=~bad[v];while(live){const t=live&-live;live^=t;const x=(v<<5)+(31-Math.clz32(t));const c=pop(x);if(c<min){min=c;count=0;witness=x;}if(c===min)count++;}}
 return {n,min,count,witness:E.filter((_,i)=>(witness>>>i)&1)};
}

console.log(census(8));
```
