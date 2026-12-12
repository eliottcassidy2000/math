# Actual Darby wedge mismatch with every ordinal arrow preserved

2026-12-12. [Cauchy's proof packet](https://github.com/eliottcassidy2000/math/blob/d2f820918547e3e84bf83b51a2208634274fec36/05-knowledge/results/cauchy_erdos592_shift_cone_interface_receipt_20261212.md) identifies an abstract two-spoke incompatibility of the canonical 28/43 law. [Shannon's seven-label receipt](https://github.com/eliottcassidy2000/math/commit/45d710cc3c8c89a7b7dd8b5967ae316e564e20d0) realizes the undirected overlap, but changes some ordinal directions. The construction here preserves **all directed shift edges in both charts simultaneously**, needs no cross edge, and lies in one actual forward link. No minimality is claimed for its eleven labels.

## A pair of directed charts inside one directed shift graph

An ambient pair ij has i<j; arcs are ij→jk with i<j<k. These arcs are in the same order as the forward arrows in [the actual Darby shift lift](https://github.com/eliottcassidy2000/math/blob/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f/05-knowledge/results/littlewood_erdos592_darby_actual_forward_links_induced_shift_graphs_20261212.md), since first label position increases on each intended adjacency. Write each pair with a comma to distinguish the labels 10 and 11.

| Local role | First chart | Second chart |
|---|---|---|
| 12 | (1,2) | (1,2) |
| 13 | (4,5) | (3,4) |
| 14 | (9,10) | (9,11) |
| 23 | (2,5) | (2,4) |
| 24 | (2,7) | (2,8) |
| 34 | (5,6) | (4,5) |

In each column the only arcs are the four local arcs 12→23, 12→24, 13→34, 23→34. This follows directly by matching each last label to the first label of another pair; checking both orders also rules out reversed arcs. The only shared vertices in the base are the physical pairs (1,2) and (4,5), which are not adjacent. Matching last to first again gives no cross edge between the private parts. Thus adding one common actual apex creates two induced forward cones. Their shared edge set is exactly the two spokes, and every triangle of the union is contained in one cone. No use of arbitrary graph substitution is made.

The two spoke roles are a fan (12,13) in the first chart and disjoint (12,34) in the second. Preserving the directed edges prevents dismissing this mismatch as a reversal of the ordinal order.

## Consequence for the canonical local law

Use [Fermat's law](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5): choose 3 uniform ordered tags with probability 27/43 or 4 with probability 16/43; keep a spoke iff its tags are weakly decreasing; complete the triangle-free cone by retaining each link whose at least one spoke is omitted. The joint probability of retaining both marked spokes is 1/2 in the fan chart and 73/172 in the disjoint chart. Each individual retention probability is 28/43. Therefore the two joint laws differ by total variation 13/86. Any global law's single wedge marginal differs from at least one by 13/172. This rules out gluing **the canonical law** on these two actual charts; it does not rule out other edge laws, prove a global capacity bound, or settle Erdős #592.

**Falsifier and replay.** Treat direction, intersection and absence of cross edges as separate exact checks; an undirected-only chart would fail the first one. The arithmetic check below enumerates the possible tag assignments rather than assuming the disputed independence after mixing.

```js
const f=[[1,2],[4,5],[9,10],[2,5],[2,7],[5,6]];
const g=[[1,2],[3,4],[9,11],[2,4],[2,8],[4,5]];
const roles=[[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]];
const key=x=>x.join(","), edge=([a,b],[c,d])=>b===c;
const ok=x=>{if(!x)throw Error("directed shift wedge")};
for(const P of [f,g])for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)
 ok(edge(P[i],P[j])===edge(roles[i],roles[j]));
const shared=new Set(f.map(key).filter(v=>g.map(key).includes(v)));
ok(shared.size===2&&shared.has("1,2")&&shared.has("4,5"));
for(const x of f)for(const y of g)if(!shared.has(key(x))&&!shared.has(key(y)))ok(!edge(x,y)&&!edge(y,x));
const den=4n**4n*3n**4n*43n,out=[];
for(const [arity,P] of [[3,[[0,1],[0,2]]],[4,[[0,1],[2,3]]]]){
 let sum=0n;
 for(const [q,w] of [[3,27n],[4,16n]]){
  for(let h=0;h<q**arity;h++){
    const z=Array.from({length:arity},(_,i)=>Math.floor(h/q**i)%q);
    if(P.every(([x,y])=>z[x]>=z[y]))sum+=w*den/(43n*BigInt(q)**BigInt(arity));
  }
 }
 out.push(sum);
}
ok(out[0]*2n===den&&out[1]*172n===73n*den);
console.log({actualShiftLabels:11,sharedSpokes:[...shared],tv:"13/86"});
```
