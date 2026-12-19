# A triangle-deletion shadow of the public two-chain tournament

The [two-chain cone](../05-knowledge/results/hardy_rule30_nested_odd_tournaments_two_chain_cone_20261211.md) stores each public single-impulse Rule 30 row in the border of a binary square matrix, encoded in the cross arcs of a tournament. The full tournament remembers all of these arcs. A natural smaller invariant does not: by time 10, an ambient switch changes two boundary entries without changing **any named score or any named one-vertex deletion's cyclic-triangle count**. This is an alias of a tournament statistic, not an alternative cell-automaton orbit or a claim about the fixed center.

## The dictionary

Write M[i,j]=1 when a_i→b_j, with both index orders as in the source. The cyclic triangles consist of the core, three per zero entry (one for each core vertex), one per descending inversion 1,0 in any column, and one per descending inversion in any row. The last two cases use two vertices from one chain and one from the other. In particular the total is determined by the row and column sums: summing the inversion terms gives
```
Σ_ij (2q−i−j) M[i,j] − Σ_i binom(rowSum_i,2) − Σ_j binom(colSum_j,2)
```
with one-based indices and q the matrix size.

More generally a vertex v is in exactly Σ_{v→w} d⁺(w)−binom(d⁺(v),2) cyclic triangles. These are precisely the out-neighbors' edges into the in-neighbors. A checkerboard switch preserves every score. If the two selected A vertices have equal global scores and the two B vertices also have equal global scores, each changed outgoing neighbor is replaced by one of the same score. Therefore each vertex retains its triangle incidence and the named one-deletion counts are identical. In contrast a two-deletion count additionally records the number of cyclic triangles through *both* deleted vertices.

## Public-board witness

At time 10, switch rows 6,9 and columns 7,8 of the 9×9 bank. The checker is 01/10, the selected A scores are 14 and the selected B scores are 7. The latest border changes because it contains row 9. The alternate bank is not isomorphic to the original since the intrinsic core and two chain orders identify every coordinate. Both tournaments have 281 cyclic triangles, the same full score vector, and the same triangle totals after each named deletion. But deleting a₁ and a₆ together changes the total by one: before the switch their shared triangle count is 2, afterward it is 1. This is the first public prefix admitting a tied-score checkerboard switch touching its newest border, by the following finite forward replay. The switch also changes two entries in the older block: it does not preserve the actual prior history.

```js
let M=[],row=[1],hits=[];
for(let t=1;t<=10;t++){
 const old=row;
 row=Array.from({length:2*t+1},(_,i)=>(old[i-2]??0)^((old[i-1]??0)|(old[i]??0)));
 if(t<2)continue;
 const q=t-1,w=row.slice(3,-1);
 for(let i=0;i<q-1;i++)M[i].push(w[q+i]);
 M.push(w.slice(0,q));
 const A=M.map((r,i)=>3+i+r.reduce((s,x)=>s+x,0));
 const B=M[0].map((_,j)=>2*q-1-j-M.reduce((s,r)=>s+r[j],0));
 for(let i=0;i<q;i++)for(let k=i+1;k<q;k++)if(A[i]===A[k])
  for(let j=0;j<q;j++)for(let l=j+1;l<q;l++)if((k===q-1||l===q-1)&&B[j]===B[l]
    &&M[i][j]===M[k][l]&&M[i][l]===M[k][j]&&M[i][j]!==M[i][l])hits.push([t,i,k,j,l]);
}
if(String(hits[0])!=="10,5,8,6,7")throw Error("first witness");
const N=M.map(r=>r.slice());
for(const i of [5,8])for(const j of [6,7])N[i][j]^=1;
function inventory(M){
 const q=M.length,n=2*q+3, arc=(v,w)=>{
  if(v>w)return !arc(w,v);
  if(w<3)return (w-v===1&&v===0)||(w-v===1&&v===1);
  if(v<3)return w>=3+q;
  if(w<3+q)return false;
  if(v>=3+q)return true;
  return Boolean(M[v-3][w-3-q]);
 };
 const d=Array(n).fill(0), T=Array(n).fill(0), pair=Array.from({length:n},()=>Array(n).fill(0));let C=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  d[arc(a,b)?a:b]++;
  for(let c=b+1;c<n;c++)if(arc(a,b)===arc(b,c)&&arc(a,c)!==arc(a,b)){
   C++;T[a]++;T[b]++;T[c]++;pair[a][b]++;pair[a][c]++;pair[b][c]++;
  }
 }
 return {C,d,T,pair};
}
const a=inventory(M),b=inventory(N);
if(a.C!==281||a.C!==b.C||String(a.d)!==String(b.d)||String(a.T)!==String(b.T)
 ||a.pair[3][8]!==2||b.pair[3][8]!==1)throw Error("inventory");
```

The split is between an aggregate observer and a jointly marked one. Compare the atlas's [oriented-block fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md#oriented-blocks-turn-cyclic-deck-fibers-into-shuffles): it uses the **named triple deck**, a stronger invariant than all one-deletion counts. The present witness does not preserve that stronger deck.
