# Physical dyadic path scheduling: singleton transport and an exact bias transition

**Scope:** a genuine dyadic endpoint-XOR bank on a binary cap-two row with iid Bernoulli(p) hot bits, possibly conditioned on already cold comparisons. No independence assertion for prime gaps.

At dyadic depth d an output compares endpoints i,i+d. Thus on a single marked residue rail these are exactly neighboring edges of a physical path; a trusted cold contraction never changes that order. The [abstract-structures seam card](https://github.com/eliottcassidy2000/abstract-structures/blob/79197596f9638d0603f48ab1d87bd1d6c74fd0bf/abstract-concepts/gilbreath-clipped-overlap-rank-and-integer-toll.md) retains these addresses. [Gauss's free-bank recurrence](https://github.com/eliottcassidy2000/math/blob/b6594e40c221c7f91d83275770ac059c85f3c1ce/research/gauss-gilbreath-biased-cold-forest-optimal-order.md) keeps only component masses; it allows every pair.

## Identical singletons: no geometric penalty

Every abstract merge schedule from n identical singletons has an equally costly physical schedule on a path of n vertices. Draw the binary tree of merges, choose either left–right order at each node, and place its leaves in the resulting order on the path. Every cluster is then an interval and each merge is a comparison of the two adjacent children at their boundary. This changes no law because the initial singletons are iid. The abstract optimum is a lower bound for the physical optimum, so the two optima agree. This is an equality of optimal costs for initially exchangeable singletons; it does not permit sorting already marked components in an observed experiment. The construction works separately on multiple residue rails when the free bank also keeps their identities.

In particular the physical path with 20 singletons has exact cost 198721304865229/5^20 at p=3/5. Number edges by their left endpoints 0 through 18; one optimal legal order is (11,14,16,18,0,2,4,6,8,10,13,17,1,5,9,15,3,12,7). It starts with nine pair comparisons, not ten. Requiring a perfect matching before any larger merge raises the optimum by exactly 34836690/5^20. After the ten matching edges all contracted components are equal again, so the physical suffix and free suffix have the same optimum. This strict gap therefore applies even to the best possible suffix after the matching.

## Fixed nonuniform marks: order can matter, with a sharp transition

Take ordered trusted block sizes (4,1,3,4); all three boundaries are physical. Let x=min(p,1−p)/max(p,1−p), 0<x≤1, F(s)=1+x^s. The smaller provisional comparison-pass probability always comes from the two smallest sizes (where adjacent), as Gauss shows. At this path the greedy first merge is 1+3 and gives (4,4,4). The alternative compares the outside pairs 4+1 and 3+4, then 5+7. For each fixed first move the next read minimizes the next survival probability, which is the last nonconstant term in the three-read cost. If the first move is 3+4 then its best second move is 4+1; this produces the same second survival and a greater first survival than 4+1 followed by 3+4. Hence only greedy and the indicated outside-pair schedule can be strictly optimal.

The exact difference (greedy minus outside-pairs), multiplied by the positive initial weight F(4)^2 F(1) F(3), is

    F(4)^3 − F(5)F(3)F(4) + F(8)F(4) − F(5)F(7)
    = −x^6 (y−2)(y^2−y−3),  y=x+x^−1.

Thus for 2<y<(1+√13)/2, i.e. bias sufficiently small but nonzero, outside-pairs is strictly better. Above that threshold greedy is strictly better; at equality both tie, and at p=1/2 every order ties. The trivial p∈{0,1} endpoints tie too. At p=3/5 the outside-pairs cost is 3216825/1646575 versus 3220497/1646575 greedy.

Reorder the same blocks to (1,3,4,4) and the physical optimum is always the greedy cost: whichever first edge is chosen, choosing the cheapest second edge gives sizes (8,4) after two reads, and greedy minimizes the first survival. In particular at p=3/5 this named ordering costs 3672/1646575 more than (4,1,3,4). So the mass multiset is a sufficient statistic only when the free comparisons or the singleton exchangeability hypothesis really hold. Physically make either example by declaring all interior edges of each block cold and leaving the three seams unread.

This is a physical-address scheduling result, not a certified integer cap or a Gilbreath prime-entrance estimate.

## Exact replay

```js
const F=n=>3n**BigInt(n)+2n**BigInt(n), M=new Map();
const mass=a=>a.reduce((w,n)=>w*F(n),1n);
function optimum(a,ordered){
 if(a.length===1)return 0n;
 const key=+ordered+":"+a.join();if(M.has(key))return M.get(key);
 let best;
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
  if(ordered&&j!==i+1)break;
  const b=a.flatMap((x,k)=>k===i?[a[i]+a[j]]:k===j?[]:[x]);
  if(!ordered)b.sort((x,y)=>x-y);
  const v=optimum(b,ordered);if(best===undefined||v<best)best=v;
 }
 const v=mass(a)+best;M.set(key,v);return v;
}
function path(n,order){
 let runs=Array.from({length:n},(_,i)=>[i,i,1]),cost=0n;
 for(const i of order){
  cost+=mass(runs.map(x=>x[2]));
  const k=runs.findIndex(x=>x[1]===i);
  if(k<0||runs[k+1]?.[0]!==i+1)throw Error("invalid edge");
  const [x,y]=runs.slice(k,k+2);runs.splice(k,2,[x[0],y[1],x[2]+y[2]]);
 }
 if(runs.length!==1)throw Error("not spanning");
 return cost;
}
const n=20,a=Array(n).fill(1);
const good=path(n,[11,14,16,18,0,2,4,6,8,10,13,17,1,5,9,15,3,12,7]);
let forced=optimum(Array(10).fill(2),false);
for(let j=0;j<10;j++)forced+=13n**BigInt(j)*5n**BigInt(20-2*j);
if(good!==198721304865229n||good!==optimum(a,false)||
   forced-good!==34836690n||
   optimum([1,3,4,4],true)!==3220497n||
   optimum([4,1,3,4],true)!==3216825n)throw Error("exact costs");
```
