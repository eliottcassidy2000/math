# The physical lift of the nine-read Petersen banks

[Lagrange classified the ten optimal logical graphs](https://github.com/eliottcassidy2000/math/blob/45220562c614d4e840e6749a3c3a53982e5f4464/research/lagrange-six-name-nine-read-graphs-and-automorphism-towers.md). [Littlewood's model](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md) gives three physical edges per question, parametrized by the three pairings of the other four names. Keep the physical choice at each selected query, without retaining any ordering of the queries. We use the coordinate permutation action, not extensions by non-coordinate slab automorphisms.

There are 3^9 lifts of each fixed labelled representative. Passing to coordinate isomorphism gives 54,358 physical types total. Every logical graph still admits a lift retaining its full logical stabilizer, and every type also admits an asymmetric lift.

| Logical graph | Physical orbit counts by stabilizer order | Fewest physical marks killing all symmetry | Labelled minimally marked choices |
|---|---|---:|---:|
| 000000111111111 | 1:1598 2:79 3:5 4:2 6:3 12:1 | 1 | 12 |
| 000010110111111 | 1:9801 2:81 | 1 | 22 |
| 000010111111011 | 1:2406 2:104 4:9 8:1 | 1 | 16 |
| 000110101110111 | 1:3237 2:78 3:12 6:3 | 1 | 24 |
| 000110101111011 | 1:9720 2:243 | 1 | 24 |
| 000110111111001 | 1:4875 2:90 4:3 | 1 | 20 |
| 000111100101111 | 1:9720 2:243 | 1 | 24 |
| 000111101110110 | 1:9801 2:81 | 1 | 26 |
| 001110111111000 | 1:202 2:122 4:35 6:5 8:2 12:6 36:1 72:1 | 2 | 72 |
| 001111011101100 | 1:1512 2:240 3:3 4:24 6:6 12:3 | 1 | 12 |

A partial mark specifies the physical copy of an edge, without specifying physical copies of the other edges. An automorphism of a partially marked bank must carry marked edges to marked edges with their physical copies. Thus the prism is broken by one mark (12 possibilities), while K3,3 needs two. The logical read budget has not changed.

## The K3,3 explanation

For an edge deleting one vertex of each shore, the pairings of the four leftover names are the one internal-shore pairing and the two cross-shore pairings. At a fixed edge its stabilizer independently swaps the two names left in each shore. It forces the within-shore pairing for the unique lift preserving the entire group; any single cross-shore marker still leaves a stabilizer of order four.

Two disjoint marked edges always retain the involution exchanging shores along the bijection matching both edges and the remaining vertices. It fixes each of the three leftover pairings for either marked edge. For incident marked edges the group fixing the unordered pair has two independent swaps: interchange the two marked leaves, or interchange the two unused names on the common endpoint's shore. The latter exchanges the two cross choices at each edge and fixes either internal choice. If both choices are internal it survives; if both are cross, a leaf interchange, with the unused swap as needed, preserves the choices. If one is internal and one cross, the edges cannot be exchanged, and the only remaining unused-name swap fails at the cross choice. Hence the 72 minimal ways are the 18 incident edge pairs times four ways to assign one internal and one of two cross pairings.

## Replay

Use pair order 01,02,...,45, and for remaining a<b<c<d use pairing order ab|cd, ac|bd, ad|bc. For each logical representative below, permute all six labels, retain exactly the maps preserving the logical edge set, then act on the ternary words by transporting their pair partitions. The table is obtained directly from these orbits; full lifts of the prism and K3,3 have three and one invariant words respectively.

```js
const R=["000000111111111","000010110111111","000010111111011","000110101110111","000110101111011","000110111111001","000111100101111","000111101110110","001110111111000","001111011101100"];
const E=[],P=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
function perm(a=[]){if(a.length===6)P.push(a);else for(let i=0;i<6;i++)if(!a.includes(i))perm([...a,i]);}perm();
const en=([i,j])=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
const M=E.map(e=>{const [a,b,c,d]=[0,1,2,3,4,5].filter(x=>!e.includes(x));return [[[a,b],[c,d]],[[a,c],[b,d]],[[a,d],[b,c]]];});
const mk=m=>m.map(en).sort((a,b)=>a-b).join(",");
const PM=P.map(p=>E.map((e,j)=>{const k=en(e.map(x=>p[x]));return [k,M[j].map(m=>M[k].findIndex(v=>mk(v)===mk(m.map(e=>e.map(x=>p[x])))))];}));
for(const rep of R){
  const edges=E.map((_,i)=>i).filter(i=>rep[i]==="1"),idx=new Map(edges.map((e,i)=>[e,i]));
  const A=PM.filter(p=>edges.every(e=>idx.has(p[e][0])));
  const W=Array.from({length:9},(_,i)=>3**i),seen=new Uint8Array(3**9),hist={};
  for(let x=0;x<seen.length;x++)if(!seen[x]){
    const orb=new Set(A.map(p=>edges.reduce((w,e,j)=>w+W[idx.get(p[e][0])]*p[e][1][Math.floor(x/W[j])%3],0)));
    for(const y of orb)seen[y]=1;
    const s=A.length/orb.size;hist[s]=(hist[s]??0)+1;
  }
  const marked=new Map();let ans=[];
  function f(i,k){
    if(!k)return +A.slice(1).every(p=>[...marked].some(([e,v])=>marked.get(p[e][0])!==p[e][1][v]));
    let ret=0;
    for(let l=i;l<=9-k;l++)for(let v=0;v<3;v++){marked.set(edges[l],v);ret+=f(l+1,k-1);marked.delete(edges[l]);}
    return ret;
  }
  for(let k=1;k<=9;k++){const c=f(0,k);if(c){ans=[k,c];break;}}
  console.log(rep,hist,ans);
}
```
The physical choices give a refinement, not new logical questions: all ternary lifts retain the same one-error minimum distance.