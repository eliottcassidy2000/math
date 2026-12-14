# Exact margins on a wheel cycle: adjacent exchange

The [single closing pivot](https://github.com/eliottcassidy2000/math/blob/6468791e9fd25db743013edc874d3788d7e7182a/research/gilbreath_wheel_unicyclic_quotient_one_pivot_inverse_20261214.md) finds a one-score optimum over unknown phases. This companion gives exact margin information **inside a fixed feasible phase chart**, not just the extrema. It complements the [general zero-cycle class-charge bound](https://github.com/eliottcassidy2000/abstract-structures/blob/1ef39dd5054b26707d420ae1eb38e8f0c5729a48/abstract-concepts/gilbreath-overlap-unit-marked-rail-and-zero-cycle-torsion.md).

Orient the sole cycle consistently. Write its edge differences as y_i=l_i+W x_i, where 0≤x_i≤u_i are integers and Σx_i=m is imposed by cycle closure. Here l_i is the lower rail endpoint; subtract the corresponding constant from the score and divide by W. The normalized score is then Σc_i x_i. Edges with u_i=0 can be discarded. Sort the surviving edge boxes by nondecreasing c_i; this is an order on spending accounts, **not** an assertion that those edges are adjacent in physical space.

**Theorem.** Between the minimum and maximum attainable normalized score, the largest gap is at most the largest adjacent gap between surviving sorted c_i. When all surviving coefficients lie on one step-d progression and cover its intervening sites, the attained values are exactly one d-step progression between the extrema. In particular for oriented weights ±1 the physical margin is one full **2W-rail**, or a singleton. Tree-only cases and charts with empty feasibility are handled separately.

**Proof.** Start with the allocation that fills the low-coefficient boxes first. Whenever box i is occupied and i+1 has capacity left, move one unit from i to i+1. Every move respects the box and cycle-total constraints. It increases the strictly increasing integer statistic Σ i x_i by one, hence terminates; the score changes by exactly c_(i+1)−c_i and never decreases. At termination, after the first occupied box every later box must be full (the strict positive capacities make the condition propagate). This is the allocation that fills high-coefficient boxes first, so it is an optimum. Reading the scores along the monotone path proves the gap bound. If adjacent increments are 0 or d, it visits every point on the d-grid; the score's residue mod d is fixed because Σx_i is fixed. For ±1 take d=2. The general gap bound is sharp when m=1 and each retained box has capacity at least one: the attainable list is exactly the coefficient list.

**Cactus consequence.** In one fixed phase chart, cycle closures live on disjoint edges and the block-cut connections fix only the phase/potential at a shared vertex. Integrating edge differences from a global anchor yields one common potential, since each cycle closes. Therefore with oriented ±1 weights all cycle margins sum to one 2W-rail. Every bridge contributes an independent W-rail. If any bridge has positive width (at least one W step), its two neighboring values fill the parity holes when added to the cycle rail: the whole cactus margin becomes a full W-rail. If all bridges are fixed, it remains a 2W-rail or a singleton. This is an exact numerator-lattice effect; unions over different charts can still have holes even with similar extrema. It does not solve general exact-margin search over unknown phases, arbitrary multi-mark quotas or prime realization.

## Replay

```js
let st=31;const r=n=>((st=(Math.imul(st,1664525)+1013904223)>>>0)>>>16)%n;
let checks=0,signed=0;
for(let z=0;z<4096;z++){
 const n=2+r(6),u=Array.from({length:n},()=>r(4)),c=u.map(()=>z%2?2*r(2)-1:r(13)-6);
 const m=r(1+u.reduce((a,b)=>a+b,0)),B=new Set;
 function visit(i,k,v){
  if(i===n){if(!k)B.add(v);return;}
  for(let x=0;x<=Math.min(k,u[i]);x++)visit(i+1,k-x,v+c[i]*x);
 }
 visit(0,m,0);
 const S=[...B].sort((a,b)=>a-b),a=c.filter((_,j)=>u[j]).sort((a,b)=>a-b);
 const D=Math.max(0,...a.slice(1).map((x,j)=>x-a[j]));
 for(let j=1;j<S.length;j++)if(S[j]-S[j-1]>D)throw Error("gap");
 if(z%2){if(S.some((x,j)=>x!==S[0]+2*j))throw Error("rail");signed++;}
 checks++;
}
console.log({checks,signed});
```

The 4,096 complete box enumerations include 2,048 signed cases. The cactus statement follows by independence and does not rely on enumerating unknown phases.
