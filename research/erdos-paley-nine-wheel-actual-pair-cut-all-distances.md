# Actual Paley nine-clock pair checks have slope four per full orbit

**PROVED** for the explicit eighteen Paley rows, with separately faulty, two-coordinate XOR checks whose address multiset is invariant under the literal nine-cycle. Write s for the number of appended full orbits, each costing nine reports. The *optimal total minimum distance* is

| Physical bank | Small s | Later s |
|---|---|---|
| All ten columns | 4,8 at s=0,1 | 4s+6 for s≥2 |
| Isolated column deleted | 3,7,12 at s=0,1,2 | 4s+5 for s≥3 |

This is distinct from [the geometric wheel two-cut problem](https://github.com/eliottcassidy2000/math/blob/c6c4181b8f532a428e987996d51f8cbaa4c3004a/research/littlewood-odd-wheel-pair-reader-rotation-budget.md). The Paley bank has no distance-two support: a full geometric five-orbit block buys sixteen units at the worst two-cut, but **twenty** units at the worst actual Paley pair once the linear regime starts. Pair checks here need not be fair.

## Two actual pairs suffice for the upper envelope

For a difference support z record its base weight followed by the numbers of crossing edges in each pair orbit. Name full pair orbits in order: spokes, and the four rim chord steps along the actual nine-cycle. After puncturing omit spokes. The [Paley row and cycle construction](https://github.com/eliottcassidy2000/math/blob/6e5a569ba24544c2f4ef7acbc9bbaa3a990b3ba5/research/project-zeros-nine-flag-signed-cycle-and-puncture-law.md) gives two complementary obstruction profiles in the full bank:
```
(8; 2,2,4,4,4), (4; 6,6,4,4,4).
```
Averaging their distances gives 4s+6 for *any* allocation. After puncturing two obstruction profiles are
```
(7; 2,4,4,4), (3; 6,4,4,4),
```
giving 4s+5. These are actual row differences, not an average over all two-subsets. In both regimes a copy each of the third and fourth rim chord orbits adds at least eight to *every* actual row-pair distance. This explains the indefinite continuation: the two displayed obstruction pairs gain exactly eight, so these two orbits can be added repeatedly with no loss. Base witnesses and the small-s exceptions are checked by the following finite certificate.

```js
const wt=x=>x?1+wt(x&(x-1)):0;
const X=[570,589,185,346,182,372,744,481,976,395,812,595,661,803,103,206,902,285];
// 5 times each actual nonsquare column label mod 19.
const rim=[1,4,5,2,8,9,7,6,3];
const edges=[rim.map(i=>(1<<i)|1),
  ...Array.from({length:4},(_,k)=>rim.map((i,j)=>(1<<i)|(1<<rim[(j+k+1)%9])))];
for(const puncture of [0,1]){
  const P=[];
  for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
    const z=(X[i]^X[j])&~puncture;
    P.push([wt(z),...edges.slice(puncture).map(es=>es.filter(e=>wt(e&z)===1).length)]);
  }
  if(P.some(v=>v.at(-2)+v.at(-1)<8)) throw Error("extension");
  const two=puncture?["7,2,4,4,4","3,6,4,4,4"]:
    ["8,2,2,4,4,4","4,6,6,4,4,4"];
  if(two.some(v=>!P.some(w=>String(w)===v))) throw Error("dual");
  const d=a=>Math.min(...P.map(([w,...v])=>v.reduce((x,u,i)=>x+u*a[i],w)));
  const opts=(s,n)=>n===1?[[s]]:Array.from({length:s+1},(_,i)=>
    opts(s-i,n-1).map(v=>[i,...v])).flat();
  const want=puncture?[3,7,12,17,21]:[4,8,14,18];
  if(want.some((v,s)=>Math.max(...opts(s,edges.length-puncture).map(d))!==v))
    throw Error("base census");
}
```
No conclusion about the Golay seam, Gilbreath, or absolute shtuka follows from this fixed-bank result.
