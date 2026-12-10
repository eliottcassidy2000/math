# Sharp zero-loss tournament flips, and all count pairs for gains at most six

This extends [Hadamard's arc-flip budget and monotone $+2$ theorem](https://github.com/eliottcassidy2000/math/tree/40d0fad9aac1d62c2ea454a80ba62a6c637d169c/05-knowledge/results/chan_pak_domino_flip_sharp_budget_20261210). Write $F$ for old Hamilton paths lost by reversing $u\to v$, $R$ for paths gained, and $H_0=h(T-\{u,v\})$. Then among zero-loss flips:
* Equality $R=2H_0$ occurs exactly by inserting the three-vertex transitive-to-triangle flip between neutral ordinal prefix and suffix tournaments. In particular the absolute counts are always $H_0\to3H_0$ on this equality rail.
* The exact possible count pairs are $1\to3$ for gain two; **$1\to5$ or $9\to13$** for gain four; and **$3\to9$** for gain six. The gain-four $9\to13$ case is not an equality case in the insertion budget.

These are statements about retaining paths, not claims about the general Chan–Pak selection problem.

## Extend the equality case from one spine to all spine paths

For $F=0$ and $R=2H_0$, every Hamilton path of the pair deletion must have exactly two legal domino insertions, and every new path must come from such an insertion. Indeed insertions into distinct deleted paths are disjoint, and each offers at least two. Along **every** deleted path, code a vertex by $a=1_{x\to u}$ and $b=1_{v\to x}$. Hadamard's zero-excess transition table then forces the word
\[
                   (10)^*\,00\,(11\,00)^*\,(01)^* .
\]
Use the strong components of the pair deletion, ordered by their ordinal sum. In a nontrivial strong component, take a directed Hamilton cycle and rotate its cut while holding every other component's spine order fixed. A tournament has such a cycle whenever strongly connected: take a longest directed cycle; any vertex with mixed contacts can be inserted, and otherwise an edge from a vertex dominated by the cycle to one dominating the cycle lets both be inserted (strong connectivity supplies such an edge).

Each nontrivial component consists entirely of 10's or entirely of 01's. If it contains a 10 and something else, rotating to start after a 10 makes some non-10 precede a 10, forbidden. If it contains a 01 and something else, rotate so a 01 precedes a non-01, likewise forbidden. Otherwise it uses only 00/11. Those cannot be constant on the component since the middle of the admissible word alternates. If both occur, choose the rotations starting with each of the two types. The predecessor of this component is fixed (possibly virtual 10) and **no state in the transition table allows both 00 and 11 as successors**, a contradiction.

In any one deleted path, the 10 prefix beats both marked vertices and the 01 suffix loses to both. Each prefix/suffix ends at a component boundary by the preceding conclusion, so they are neutral ordinal blocks in the full tournament. Strip them. The remaining deleted core is an increasing sequence of singleton components, alternating 00 and 11 and starting/ending 00. If it has $j\ge3$ vertices, the new path $y_2\to\cdots\to y_j\to v\to u\to y_1$ does not come from an insertion: deleting the domino leaves a bad join. This contradicts equality. With only one core vertex, the flip makes the unique triangle. The prefix and suffix counts multiply both Hamilton counts, proving the claimed absolute pair. Conversely any such ordinal construction attains equality.

## All small gains

If the deleted tournament is not transitive then it contains a triangle and $H_0\ge3$: its three Hamilton paths can each be extended by inserting other vertices without changing their relative order. So gain four requires a transitive deletion. For gain six, a nontransitive deletion forces $H_0=3$ and equality; hence it gives $3\to9$ by the preceding proof.

On a transitive deletion, strip an initial run of 10 and a terminal run of 01 as above. With $F=0$ the remaining core has at least one vertex and starts and ends in 00: otherwise the end insertion would be a lost old path or the trimming would not have been maximal. If that core has $m\ge2$ vertices, then $R\ge2+2^{m-2}$: a path through the new domino is obtained by placing the increasing subset containing the last and omitting the first vertex before it. All $2^{m-2}$ choices work, as do the empty and full subsets. Therefore only cores of length at most four can have gain up to six.

The exact core table below records all such words. Digits 0,1,2,3 mean 00,01,10,11 respectively. The unique order of any chosen subset and its complement gives the domino counts. The starting count is checked by the literal Hamilton path recurrence, not inferred from the gain.

| Core word | R | Old count |
|---|---:|---:|
| 0 | 2 | 1 |
| 00 | 4 | 1 |
| 030 | 4 | 9 |
| 010 or 020 | 6 | 3 |

```javascript
function check(w) {
 const m=w.length,n=m+2,a=[...w].map(x=>+x>>1),b=[...w].map(x=>+x&1);
 let F=0,R=0;
 for(let mask=0;mask<1<<m;mask++){
   let i=-1,j=m;
   for(let x=0;x<m;x++)if(mask>>x&1)i=x;else if(j===m)j=x;
   F+=Number((i<0||a[i])&&(j===m||b[j]));
   R+=Number((i<0||!b[i])&&(j===m||!a[j]));
 }
 if(F||R>6)return null;
 const G=Array(n).fill(0),edge=(i,j)=>{G[i]|=1<<j};
 edge(0,1);
 for(let i=0;i<m;i++){
   if(a[i])edge(i+2,0);else edge(0,i+2);
   if(b[i])edge(1,i+2);else edge(i+2,1);
   for(let j=i+1;j<m;j++)edge(i+2,j+2);
 }
 const all=(1<<n)-1;
 function dp(mask,last){
   if(mask===all)return 1;
   let x=(last<0?all:G[last])&~mask,s=0;
   while(x){const q=x&-x;x-=q;s+=dp(mask|q,31-Math.clz32(q));}
   return s;
 }
 return [w,R,dp(0,-1)];
}
const words=["0","00",...Array.from({length:4},(_,i)=>"0"+i+"0"),
   ...Array.from({length:16},(_,i)=>"0"+i.toString(4).padStart(2,"0")+"0")];
const out=words.map(check).filter(Boolean);
console.log(out);
if(JSON.stringify(out)!==JSON.stringify([["0",2,1],["00",4,1],["010",6,3],["020",6,3],["030",4,9]]))
 throw Error("core census");
```
