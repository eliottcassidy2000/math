# Equality shores for the physical cubic paired-loss bound

Use the actual four-center, two-page local loss table in fifths of an edge,
```
L=(0,8,11,14,12)  over F_5.
```
[Fermat certifies the table and the exact universal cubic marked lower bound](https://github.com/eliottcassidy2000/math/commit/b76f22bbe76ed6382bcebac356a62983490c1186). Its value for nonzero mass W is L(W)+L(2W). We classify **which cubic shores attain it** in the same marked residue model.

**Theorem.** A cubic shore attains the bound for any (equivalently every) nonzero W iff some component has a bridge e such that one of its two lobes can be made bipartite by deleting a single internal edge f. In every attaining assignment, e and f are the only nonzero charts, charged W and 2W respectively. The all-zero mass case has loss zero with no structural requirement. For physical chart realization keep the prior triangle-free and central-width hypotheses. This is not a structure theorem for unrestricted extremal graphs of Erdős #600.

## Rigidity of the paired charge graph

The [paired ledger](https://github.com/eliottcassidy2000/math/commit/a5cdb02cc5cbb64dca88407912c6aa0affa2acff) replaces every physical chart by a loop or edge on the three lifted perfect-matching indices. At each index the incident charge, counting loops twice, equals 2W. The actual L is **strictly** subadditive when both summands are nonzero; check all ten unordered pairs including repeats. Thus compression of two genuinely charged parallel edges or loops would strictly lower cost. The small exact replay below shows that for each nonzero W the only optimal compressed configurations put one 2W edge between two indices and one W loop at the remaining index. Consequently every optimum in the physical shore has one chart e of label W whose two lifts belong to one matching, and one chart f of label 2W whose two lifts are in separate matchings.

This conclusion holds in **every** decomposition of the bipartite double cover, because its proof uses only the attached residues. Every perfect matching can be included in a decomposition (its complement is 2-regular bipartite). Therefore, in every perfect matching the two lifts of e occur together or not at all; no perfect matching contains both lifts of f.

## Why this forces a bridge

In any graph, the two lifts of a bridge occur together or not at all in every perfect matching of the bipartite double cover: on either side of the original cut, equally many vertices are present on the two sheets, so matching crossings in the two directions must balance. Conversely, in a regular graph any nonbridge lies on an ordinary cycle. Start with every directed lift edge weighted 1/3, a strictly positive fractional perfect matching. Increase the weights of the lifts in one cyclic direction by a small ε and decrease the opposite ones by ε. Every row and column sum stays one; small ε keeps all weights nonnegative. Because any fractional perfect matching of a bipartite graph is a convex combination of perfect matchings, the unequal directed weights on the marked edge show that not all perfect matchings couple its two lifts. Thus e is a bridge and f is not.

Delete e. Each lobe is connected with all internal degrees three except its port of degree two. Neither lobe can be bipartite: summing degrees on its two shores would give three times an integer equal to ±1. If a lobe has all edge charges zero, its odd cycle forces all its vertex residues to zero (the field has odd characteristic). The nonzero edge f must therefore lie in the same original component as e, as otherwise both lobes at e would be zero. Within this component the lobe not containing f is zero, so the charged lobe's port has phase W. Delete f from that lobe; it remains connected since f is not a bridge. All its remaining edges have charge zero. A nonzero port then forces alternating phases ±W on a bipartition, so the lobe has become bipartite. The ends of f are on the + shore because its label is 2W.

Conversely, if one lobe becomes bipartite after deleting an internal edge f, f joins vertices on the same shore of that bipartition; otherwise the original lobe was already bipartite. The port lies on that same shore: the two missing degrees from f and the one from the bridge must give a difference divisible by three, which would be ±1 if the port were on the opposite shore. The port's shore therefore exceeds the other shore by one vertex. Assign W and −W on these shores and zero everywhere else. The total mass is W, f pays L(2W), e pays L(W), and every other edge is tight. This attains the bound. In particular the bridged cubic graph and the no-perfect-matching hub examples agree not by matching existence, but by the pointed almost-bipartite lobe they retain.

## Six-label replay

```javascript
const L=[0,8,11,14,12];
for(let i=1;i<5;i++)for(let j=i;j<5;j++)if(!(L[(i+j)%5]<L[i]+L[j]))throw Error([i,j]);
for(let W=1;W<5;W++){
  const r=2*W%5,target=L[W]+L[r];
  let count=0;
  for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++){
    const v=[a,b,c,(W+30-3*(a+b))%5,(W+30-3*(a+c))%5,(W+30-3*(b+c))%5];
    const cost=v.reduce((s,i)=>s+L[i],0);
    if(cost<target)throw Error([W,v]);
    if(cost===target){
      count++;
      const j=v.slice(0,3).indexOf(r);
      if(j<0||v[5-j]!==W||v.filter(Boolean).length!==2)throw Error([W,v]);
    }
  }
  if(count!==3)throw Error([W,count]);
}
```
