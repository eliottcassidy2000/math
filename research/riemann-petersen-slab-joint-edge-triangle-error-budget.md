# Sharp joint edge and triangle reading for the Petersen slab

Hardy's triangle distance and Littlewood's named-edge distinction give an exact joint budget when neither the triangle register nor its metric gauge is supplied. Take the words to be all labeled Petersen graphs on ten fixed vertices and their complements (include the latter only if the global sign is unknown). Read the 45 edge bits and the 120 triangle parities, with independent budgets in the two banks. Write E = 2 edge errors + edge erasures, and T = 2 triangle errors + triangle erasures. Uniform unique recovery holds **exactly** when

    E < 24 and (E < 8 or T < 32).

Thus a triangle bank with T ≤ 31 raises the edge budget from 7 to 23, but it can never go above 23. A nearest pair for each obstruction has bidegree (8,32) or (24,0). This is full-bank robustness, not an optimal sparse query count.

## Proof

For unequal triangle registers, Hardy's census gives triangle distance at least 32, including reversal. Distinct gauges have edge distance at least eight: for two cubic gauges see the finite check below; for two complements use the same check; for a cubic and a 6-regular gauge compare their edge counts, 15 versus 30. A transposition attains the pair (8,32). For adjacent vertices this uses no common neighbors, and for nonadjacent vertices it uses their unique common neighbor. In both cases the changed-edge graph is K_(2,4). Its odd triples consist of one vertex from each part and one of the four outside vertices, giving 2·4·4 = 32.

With equal triangle registers the difference is a cut: fix a vertex r and recover every difference on ij by XORing the differences on ri and rj. By Hardy's gauge classification different cubic gauges in the same register differ by a four-vertex star cut (take either one as the reference Petersen graph), hence their distance is 4·6 = 24; complementing both preserves distance. If one gauge is cubic and one 6-regular, switch a set of size k ≤ 5. For a vertex outside the cut its number of original cross edges must be (k−3)/2; inside it must be (7−k)/2. This requires k odd and at least 3, and k=3 would require zero outside cross edges but two per inside vertex, impossible. The mixed-degree distance within one register is therefore 25. A star switch attains (24,0).

A pair can produce one common corrupted observation exactly when its distances in both banks lie within the respective E and T thresholds. In each bank erase as many disagreements as the budget allows and divide the leftover disagreements between the two error budgets. Applying this independently to the two minimal pairs proves both directions.

## Replay for the minimum labeled edge distance

Represent vertices by pairs of five symbols. The coordinate S5 is transitive on ordered disjoint pairs of pairs and on ordered intersecting ones. Thus for every relabeling of a reference Petersen graph one can fix the first image to 01 and the second to 02 or 23 by postcomposing with a coordinate symmetry. Enumerate the remaining eight images. This exhausts all labeled cubic gauges, not just the six with the particular triangle register. The first nonzero edge distance is eight.

```js
const v=[];
for(let i=0;i<5;i++) for(let j=i+1;j<5;j++) v.push((1<<i)|(1<<j));
const a=v.map(x=>v.map(y=>+(!(x&y))));
const es=[];
for(let i=0;i<10;i++) for(let j=i+1;j<10;j++) es.push([i,j,a[i][j]]);
let min=45, visits=0;
function visit(p,used){
  if(p.length===10){
    visits++;
    const d=es.reduce((n,[i,j,b])=>n+(b^a[p[i]][p[j]]),0);
    if(d) min=Math.min(min,d);
    return;
  }
  for(let k=1;k<10;k++) if(!(used&(1<<k))) visit([...p,k],used|(1<<k));
}
for(const k of [1,7]) visit([0,k],1|(1<<k));
if(visits!==80640||min!==8) throw Error([visits,min]);
```

Sources in the archive: [Hardy: triangle distance and six cubic gauges](./hardy-five-cube-two-graph-gauge-and-reading-distance.md); [Littlewood: sparse physical-edge budgets given the register](./littlewood-petersen-slab-hidden-coordinate-one-lie.md); [Shannon: including the complementary gauges](./shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md). The exact cut kernel is the analogue of the Gilbreath XOR shadow: more measurements of the projection cannot replace named data in its kernel. The result concerns this finite model, not the Gilbreath conjecture or a new tower rung.
