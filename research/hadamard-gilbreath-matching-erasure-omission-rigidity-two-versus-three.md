# Maximum-erasure matching banks: all omissions independent for two pairs, but not three

Extend [Neményi's singleton maximum-protection bank formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797907603119529) and [Heraclitus's one-singleton equality classification](https://github.com/eliottcassidy2000/math/blob/20ec141780d1494451c9f895c38930efd47b040b/research/heraclitus-matching-reversal-one-singleton-max-erasure-bank.md).

For two flipped matching edges and J singleton vertices, **all 4^J named optimal banks** occur: keep the forced ten-pair matched core and every singleton diagonal; independently omit one of the two distal matched contacts in each direction at each singleton. Thus the size is 10+3J, as expected. For three flipped edges independence is already false at two singleton vertices: the eight-vertex path with the singleton at each end has exactly **56 of 81** such banks feasible. The other 25 all fail a physical orientation. This classifies equality in the first two cases of the omission-choice question, not all mixed forests.

## Two matching edges, arbitrary singleton count

The root forcing tests require the ten matched core pairs and, for each singleton, at least 3 contacts from its diagonal and its two possible distal contacts in each direction. Equality forces the diagonal plus exactly one contact per direction, so the omission assignments above exhaust the candidates.

For sufficiency orient the contracted quotient tree. If it has at least two sources, their local swaps or singleton diagonals already give two distinct eligible bank pairs. Otherwise it has exactly one source and the quotient is oriented away from it. Each nonroot matched component receives one arrow, retains exactly the distal endpoint in one of the charts, and each nonsource singleton is killed.

If the source is matched, its local swap and a core pair with the distal endpoint of the other component give two. If the source is singleton, its diagonal gives one, and each of the two distal surviving matched endpoints is eligible in one chart. If either contact was not omitted, we are done. Otherwise the endpoints must belong to opposite charts (there is only one omitted contact per direction). Their ordered core pair is present: they cannot both be near relative to each other, for then the singleton root would lie beyond both disjoint far sides of those matched edges. This gives the second pair. Hence all 4^J choices survive one erasure.

## Failure of fully independent omission masks at M=3

Label the path in order 6,1,0,2,3,5,4,7. The three flipped edges are A={0,1}, B={2,3}, C={4,5}, and the singleton endpoints are 6 and 7. The distal endpoints relative to 6 are 0,3,4, and relative to 7 are 1,2,5.

Every optimum must have the same matched core of 24 pairs, both singleton diagonals, and omit one distal contact in each direction at each singleton; this gives 81 candidate banks of size 34. The exact count of feasible ones is 56. The forbidden condition is precisely that the pair of omissions at 6 contains A and the pair at 7 contains C (each set contains its specified component in 5 of its 9 possible ordered pairs, so 25 failures).

A concrete witness: omit A in both directions at 6, omit A outgoing and C incoming at 7. In the first chart use arcs 0→1,2→3,5→4,0→2,5→3,6→1,7→4. The source sets in the two charts are respectively {0,5,6,7} and {6,7}. The only eligible bank pairs are the two singleton diagonals: 0→6 and 5→7 were omitted, and the cross contacts 0→7,5→6 are near rather than distal. The target is three pairs.

## Exact replay of the 81 cases

```js
const E=[[0,1],[2,3],[4,5],[2,0],[5,3],[6,1],[7,4]],comp=E.slice(0,3),n=8;
let adj=Array.from({length:n},()=>[]);
E.forEach(([u,v],i)=>{adj[u].push([v,i]);adj[v].push([u,i]);});
function far(r,i){let q=[r],seen=new Set(q);for(let j=0;j<q.length;j++)for(let[y,k]of adj[q[j]])if(k!==i&&!seen.has(y)){seen.add(y);q.push(y);}return seen.has(comp[i][0])?comp[i][1]:comp[i][0];}
let core=new Set;
for(let i=0;i<3;i++){let[u,v]=comp[i];core.add(u*n+v);core.add(v*n+u);
 for(let j=0;j<3;j++)if(i!==j)for(let x of comp[i])for(let y of comp[j])if(x===far(comp[j][0],i)||y===far(u,j))core.add(x*n+y)}
let good=0,bad=0;
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++){
 let bank=new Set(core);for(let [s,x,y]of [[6,a,b],[7,c,d]]){bank.add(s*n+s);for(let j=0;j<3;j++){let w=far(s,j);if(j!==x)bank.add(s*n+w);if(j!==y)bank.add(w*n+s);}}
 if(bank.size!==34)throw Error("bank size");
 let fail=false;for(let m=0;m<128;m++){let H=[new Set,new Set];for(let i=0;i<7;i++)for(let t=0;t<2;t++){let h=((m>>i)&1)^(t&&i<3?1:0);H[t].add(E[i][h?0:1]);}let k=0;for(let u=0;u<n;u++)if(!H[0].has(u))for(let v=0;v<n;v++)if(!H[1].has(v)&&bank.has(u*n+v))k++;if(k<3)fail=true;}
 if(fail!==((a===0||b===0)&&(c===2||d===2)))throw Error("classification");
 if(fail)bad++;else good++;
}
if(good!==56||bad!==25)throw Error("total");
```

Three archival transfers: [September signed-cycle rigidity audit](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/overnight2_20260906_signed_cycle_audit.md) motivates checking all equality cases, not just one attainment; [no-three-in-line diagonal-density audit](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/overnight8_20260906_no3line_diagonal_density.md) keeps the actual row-column pairing; [marked Moore permutation banks](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/moore_marked_grid_primitive_permutation_bank_20261210.md) suggests that an apparently independent pair of omissions may violate an actual common transport.

Local phase banks only; no prime adjacency claim.
