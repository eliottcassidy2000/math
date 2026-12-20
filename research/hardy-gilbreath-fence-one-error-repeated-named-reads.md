# Eleven fixed residue reads repair one wrong report

[Heraclitus's erasure census](https://github.com/eliottcassidy2000/math/blob/416869617818103c1e5f8ae07dd185bd78020250/research/heraclitus-gilbreath-optimal-fence-named-read-erasure-budget.md) shows that one unflagged wrong answer cannot be corrected if every prime is read at most once. Allow fixed repeated requests with at most **one wrong answer**, not one permanently bad prime. The exact budget becomes **11**, with a unique multiplicity bank:
```
prime          37 41 47 53 61 67 71
multiplicity    1  1  2  2  2  1  2
```

A fixed transcript bank corrects one wrong answer iff every pair differs in at least three positions. The [61-fence replay](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) gives exactly 15 inclusion-minimal pair difference masks. All are pairs:
```
47–71  47–67  67–71  37–71  37–47
47–61  61–71  53–67  53–71  47–53
53–61  41–71  41–53  41–61  61–67
```
Thus each pair in this small graph demands that its two multiplicities sum to at least three. A prime outside the graph does not help hit these constraints, and covering them already protects every other difference mask.

## A short optimality proof

If any multiplicity is zero, each neighbor needs three. All vertices except 37 and 41 have at least four neighbors, so this costs at least 12. If 37 is zero, 47 and 71 already cost six. The remaining 41,53,61 form a triangle requiring at least five; if 67 is positive add one, and if 67 is zero then both 53 and 61 need three and the same bound follows. If 41 is zero, its neighbors 53,61,71 cost nine and the remaining pair 47–67 costs another three.

So a minimum bank of size at most 11 has all seven multiplicities positive. The vertices given an extra copy must cover every edge. The unique largest independent set is {37,41,67}: without 37, vertices 53 and 71 are universal and the remaining four admit at most two independent vertices. With 37, its four nonneighbors {41,53,61,67} have just one nonadjacent pair, 41 and 67. Therefore the unique minimum cover is {47,53,61,71}, of size four. Repeating those four gives the displayed bank.

Append to the pinned 61-fence replay:
```js

const ds=[...new Set(A.flatMap((a,i)=>A.slice(i+1).map(b=>a.reduce((m,r,j)=>m|((r!==b[j])?1<<j:0),0))))];
const ms=ds.filter(m=>!ds.some(n=>n!==m&&(m&n)===n));
const msP=ms.map(m=>P.filter((_,j)=>m>>j&1));
const active=[...new Set(msP.flat())].sort((a,b)=>a-b);
let opt=100,opts=[],checked=0,q=Array(active.length).fill(0),E=msP.map(S=>S.map(p=>active.indexOf(p)));
function rec(i,sum){
 if(sum>opt)return;
 if(i===active.length){checked++;if(E.every(S=>S.reduce((a,j)=>a+q[j],0)>=3)){
   if(sum<opt){opt=sum;opts=[]}opts.push(q.slice())
 }return;}
 for(let t=0;t<=3;t++){q[i]=t;rec(i+1,sum+t)}
}
rec(0,0);
const col=Array(A.length).fill(-1);let bad=false;
for(let i=0;i<A.length;i++)if(col[i]<0){col[i]=0;const Q=[i];for(const a of Q)for(let b=0;b<A.length;b++)if(D[a][b]===2){if(col[b]<0){col[b]=1-col[a];Q.push(b)}else if(col[b]===col[a])bad=true;}}
if(msP.length!==15||msP.some(s=>s.length!==2)||opt!==11||JSON.stringify(opts)!=='[[1,1,2,2,2,1,2]]')throw Error('multicover');

```

The result concerns fixed banks for a single erroneous report, not adaptive repeated reads, persistent residue faults, or identifying prime starts.
