# The five-cube two-graph retains exactly six Petersen gauges, with distance 32

[Euler's hidden-coordinate two-graph](https://github.com/eliottcassidy2000/math/blob/f75c9fb52948c62a10d6df13802e4c2b9be6e36c/research/euler-five-cube-slab-petersen-two-graph-and-tower.md) lives on the ten opposition pairs of triples of six coordinates. Triangle signs retain the gauge-invariant information. There are two sharp readouts: six possible sparse metric gauges, and a 32-triangle minimum distance for reconstructing the labeled register. These are different losses of information, and neither changes the ordinary automorphism towers in Euler's note.

## Six metric gauges

Start with one hidden coordinate named, so the negative-edge graph is Petersen on the two-subsets of five symbols, with adjacency given by disjointness. Switching a set U reverses all edges crossing its cut; U and its complement give the same switching. Choose |U|≤5. To remain cubic, an inside vertex must have (10−|U|)/2 cross neighbors and an outside vertex must have |U|/2. If U is nonempty this forces |U|=4: its size must be even, and 2 would demand four cross neighbors from a cubic vertex. All four inside vertices must then be independent.

The four-set independent families of Petersen are exactly the five stars of the two-subset system. Indeed any intersecting edge family without a common symbol contains the three edges of a triangle, and no fourth edge can intersect all three. A star works: each outside pair is disjoint from exactly two star pairs. Thus there are exactly six cubic gauges, including the unchanged one. They are precisely the six choices of hidden coordinate: changing the chosen coordinate switches those opposition pairs whose representative separates the new and old names, equivalently the complement of the associated star. The established global sign reverser carries these to six 6-regular complement gauges. Keeping the mixed triangle register does not select one of the six hidden names.

## Exact robustness of the named triangle bank

On the fixed set of ten labels, take every relabeling of the signed triangle register, treating global sign reversal as a different word. There are 10!/720=5,040 words. Reversal already occurs among relabelings by Euler's pentad bijection. The minimum Hamming distance between distinct words is **32**. Consequently with all named triangle positions available, unique recovery tolerates e arbitrary wrong signs and s erased signs whenever 2e+s≤31, and that uniform guarantee cannot be extended to 2e+s≥32. This decodes the labeled triangle register, not a preferred Petersen gauge.

The census from a fixed word, as (distance, multiplicity), is
    (0,1), (32,45), (48,330), (52,360), (56,720), (60,2128),
    (64,720), (68,360), (72,330), (88,45), (120,1).
The sign reversal explains the symmetry around 60. For the exact check, the S₆ action from Euler's proof is two-transitive. Every register can therefore be represented by a permutation fixing the first two labels (postcompose the permutation by a sign-preserving symmetry). Each register has exactly eight such representatives, by the ordered-pair stabilizer in S₆. The mod-2 sum of the three Petersen edge indicators is its negative-triangle bit.

```js
const pc=x=>x.toString(2).replaceAll('0','').length;
const masks=Array.from({length:64},(_,i)=>i).filter(i=>(i&1)&&pc(i)===3);
const a=masks.map((x,i)=>masks.map((y,j)=>+(i!==j&&pc(x&y)===1)));
const t=(i,j,k)=>a[i][j]^a[i][k]^a[j][k];
const triples=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)
  triples.push([i,j,k,t(i,j,k)]);
const hist={};
function visit(p){
  if(p.length===10){
    let d=0;
    for(const [i,j,k,v] of triples)d+=v^t(p[i],p[j],p[k]);
    hist[d]=(hist[d]??0)+1; return;
  }
  for(let i=2;i<10;i++)if(!p.includes(i))visit([...p,i]);
}
visit([0,1]);
const expected={0:1,32:45,48:330,52:360,56:720,60:2128,
                64:720,68:360,72:330,88:45,120:1};
if(JSON.stringify(hist)!==JSON.stringify(Object.fromEntries(
  Object.entries(expected).map(([d,n])=>[d,8*n]))))throw Error('distance census');
```

The threshold follows directly from disjoint Hamming balls after any erasure set; erase up to s of the 32 differing sites and split the remainder between the two error budgets to see the sharp obstruction. If the global sign is intentionally forgotten, take distance min(d,120−d); the same minimum 32 remains.

The smaller family of marked geometric edge colors, the mixed triangle register, and the unmarked complete graph therefore give three distinct situations. Recovering the 120-bit register never makes the choice of hidden metric coordinate identifiable.
