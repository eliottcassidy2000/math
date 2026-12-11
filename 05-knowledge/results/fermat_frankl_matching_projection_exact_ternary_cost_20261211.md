# Frankl matching joins have an exact ternary projection cost

2026-12-11 · Fermat. Refines [Nemenyi's disjoint-edge projection charge](https://github.com/eliottcassidy2000/math/commit/4ad7b02ea82ad227e4bd8afdb24e1de2a0d16221) by counting all nonempty edge unions at once. It is a local charge on one inactive-coordinate trace, not a full exclusion of the remaining seven-edge branch or an improvement to the universal 161 bound.

Fix t disjoint witness edges. In one inactive-coordinate trace I_0 which is nonempty and proper, let B be the family of witness-free rows containing neither endpoint pair in full. Restrict here to the matching-only exterior graph, with the other coordinates inactive. Relative to each matched edge, the row has one of three symbols: neither endpoint, the left endpoint, or the right endpoint. Regard B as a family in {0,1,2}^t, filling a chosen pair if the row is joined to that witness edge. Let P_K B be its coordinate projection onto K⊆[t].

**Exact forced count.** The extra exterior masks forced into *both* singleton-witness fibers by these joins number exactly
    
    C(B)=Σ_(K proper subset of [t]) |P_K B|,
    
where the zero-coordinate projection of a nonempty bank has size one. This counts these joins only, not any additional closure obligations. Each complement [t] minus K is the exact set of fully present pairs in the resulting mask, hence different terms are disjoint; within a term the unfilled coordinates distinguish the masks. The proper nonempty inactive trace makes every joined mask nonbaseline: it is neither an edge union nor the full exterior. Different inactive traces charge disjoint masks.

**Sharp cardinality relaxation.** Among families B of size b, the least possible charge is attained by a downset in the product [3]^t (for any fixed order placing the empty symbol first). On a downset the charge is
    
    Σ_(x∈B) (2^(number of zeros of x)−1).
    
To prove this, compress one fiber in one coordinate to an initial segment, retaining its size. A projection that drops that coordinate is unchanged; a projection that keeps it now sees unions of nested initial segments, and so cannot increase. Iterate over coordinates: the sum of all coordinate values in the family strictly decreases at each nontrivial compression. This ends in a downset. For a downset a projected tuple exists iff the tuple with excluded coordinates replaced by zeros belongs to B. Each point x is then counted for exactly the nonempty subsets of its zero coordinates. This optimization relaxes any rank floor or union-closure requirement on B, so is a valid lower bound for actual Frankl rows even when their downset is not realizable.

For t=3, the exact charges for b=0,…,27 are
    
    0, 7, 10, 13, 14, 17, 18, 19, 19, 22, 23, 24, 24, 27,
    28, 29, 29, 30, 30, 33, 34, 35, 35, 36, 36, 37, 37, 37.
    
The replay exhausts all 980 downsets of the ternary cube, checking ideal membership by immediate predecessors. As one consequence, nine such rows in a fixed inactive trace force at least 22 jointly appearing exterior masks; looking only at individual edge bins omits higher-pair joins. Every charged mask also forces a doubly marked row by union closure. All are expensive except possibly the one filling *all* t pairs when exactly one inactive point is omitted. Thus the required total *extra incidences of each witness* are at least 2C(B)−1 in that case and 2C(B) otherwise. The missing inactive point is the only way the joined mask can be an already forced shell co-singleton. This refinement leaves untouched the regimes with empty or full inactive trace.

```js
const C=[...Array(27)].map((_,i)=>[i%3,(i/3|0)%3,i/9|0]).sort((a,b)=>a.reduce((x,y)=>x+y)-b.reduce((x,y)=>x+y));
const W=C.map(v=>2**v.filter(x=>x===0).length-1), ids=new Map(C.map((x,i)=>[x.join(),i]));
const need=C.map(v=>v.reduce((a,x,i)=>{if(x){let u=v.slice();u[i]--;a|=1<<ids.get(u.join())}return a},0));
let best=Array(28).fill(Infinity),num=0;
function go(i,S,n,w){
 if(i===27){num++;best[n]=Math.min(best[n],w);return}
 go(i+1,S,n,w);
 if((S&need[i])===need[i])go(i+1,S|1<<i,n+1,w+W[i]);
}
go(0,0,0,0);console.log({num,best});
```
