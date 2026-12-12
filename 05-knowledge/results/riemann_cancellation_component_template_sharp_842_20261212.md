# The 842-edit radius is sharp even with the full residual component geometry

The [842-edit uniqueness argument](https://github.com/eliottcassidy2000/math/commit/81ccacc6dd1d1ebd705f83bfaaf700fb1a2e84c1) applies to the eight-shore degree template of the thirds cancellation graph. The seminar also found a degree-only ambiguity at 843. The following strengthens it: **there are two isomorphic clean graphs with different shore partitions and an ambiguous midpoint at exactly 843 edits per vertex, even when each graph has all 32 residual components on the same vertex sets**, each bipartite, 147-regular and of diameter three, meeting every shore in 54 vertices. Both clean graphs are vertex-transitive. Therefore knowing the residual component sets and bipartition does not by itself improve the template radius. These are explicit alternative template graphs, **not** two relabelings of the actual algebraic cancellation graph.

## A common 32-component bipartite template

Let a∈{0,…,7} be a shore with partner a⊕1, let s∈{0,1} be the residual bipartition side, and let j∈Z/864. The component index is j mod 32. A shore contains 1728 vertices (both values of s). Put
```
T = {32h : 0 ≤ h < 21} ⊂ Z/864.
```
In the first clean graph, put all dense edges between shores a and a⊕1. The residual edges go from (0,a,j) to (1,b,j+h) for h∈T and all b≠a⊕1. Thus each row gets 21 residual neighbors in every nonpartner shore, including its own. Each proposed residual component has 216 vertices on each side, and degree 147. Any two vertices on one side share at least 78 neighbors, so an opposite nonadjacent pair is connected in three steps. Since 147<216, each of the 32 components is connected with diameter exactly three. Each component has 27 vertices of each bipartition side in each shore. These are precisely the coarse features of the [actual residual geometry](https://github.com/eliottcassidy2000/math/commit/6353050ca1fa4ee2b5fe8d42ec59ee351fcf869b). Cyclic shifts in j, partner-preserving permutations of shore names, and reversal of s together with j↦−j prove vertex transitivity.

For the second model flip every shore pair **on one side of the residual bipartition**, by (s,a,j)↦(s,a⊕s,j). Transport the entire first graph under this permutation, rather than choosing its residual ad hoc. This preserves the actual component sets and both bipartition sides. Outside cross-side edges the two clean graphs agree. At a row (0,a,j), dense cross-side neighbors change from a⊕1 to a. In the union of dense and residual edges, the shift class T is still present to every shore. For a shift not in T, the old-only edge goes to a⊕1 and the new-only edge to a. Each shift not in T is a perfect matching of the two sides in either difference graph.

There are 843 such shifts. Remove 421 of the old-only matchings and add 422 of the new-only matchings. Every vertex is then edited 843 times relative to either clean graph. The underlying shore partitions differ: every old shore is split 864/864 between two new shores. Thus 842 is exactly the largest guaranteed radius for this component-aware template, not merely for the degree-only class.

## A necessary equality test on the actual graph

For two clean explanations at radius 843 the two-sparse overlap step still applies: the lower bound 1728−147−843=738 on a positive cell is greater than a third of a shore. The common-neighborhood bound 147+21 plus the size of the partner overlap forces every split cell to have size at least 864, so both cells of a split shore are exactly 864. At every such vertex equality then forces **all 21** old-to-new and new-to-old residual rescues and exactly 126 common residual neighbors. Thus a proof excluding 843 for the actual cancellation graph can target a saturated rescue condition, rather than all possible perturbations. The synthetic graphs above meet this condition but do not reproduce the entire fine residual matrix or its spectrum.

## Archive connections

- [Heisenberg tournament depths over prime powers](https://github.com/eliottcassidy2000/math/commit/2ac60ea0377dd01383e9437dd98bccf3e0c972dd) retain separately the coordinate acted on and the underlying partition of states. Here a deterministic flip on just one side preserves the component incidence while changing the orientation partition.
- [The exact Gilbreath distinct-start union](https://github.com/eliottcassidy2000/math/commit/5970ba914de3bfd48c734897575e3496ec1f5919) separates the space of possible lifts from aggregate incidence counts. Two clean explanations here have the same aggregate geometry and literally the same vertex component sets, but different shore assignments.
- [Binary reader thresholds with a bounded miss budget](https://github.com/eliottcassidy2000/math/commit/a3ce068d2a408421a8cacdfc9f3e138515001eb9) suggest asking for a sharp allowance rather than an average failure rate. Here the edits are deterministic per vertex and are balanced by explicit perfect matchings, not by a probabilistic approximation.

## Exact replay

The cyclic translation in j reduces the row checks to one representative of each side and each shore. Each shift below acts as a perfect matching; the code checks both local distances to the midpoint as well as the equal component structure.
```js
const m=864, q=32, k=8;
const res=Array.from({length:21},(_,i)=>q*i), banned=new Set(res);
const rest=Array.from({length:m},(_,i)=>i).filter(i=>!banned.has(i));
const cutOld=new Set(rest.slice(0,421)),cutNew=new Set(rest.slice(0,422));
const id=(s,a,j)=>(s*k+a)*m+j;
function split(v){return [Math.floor(v/(k*m)),Math.floor(v/m)%k,v%m];}
function flip(v){const [s,a,j]=split(v);return id(s,a^s,j);}
function old(v,onlyResidual=false){
 const [s,a,j]=split(v),out=new Set();
 if(!onlyResidual)for(let z=0;z<2;z++)for(let h=0;h<m;h++)out.add(id(z,a^1,h));
 for(let b=0;b<k;b++)if(b!==(a^1))for(const h of res)
  out.add(id(s^1,b,(j+(s?-h:h)+m)%m));
 return out;
}
const second=(u,r=false)=>new Set([...old(flip(u),r)].map(flip));
const mod=(u,v)=>{const [s,a,j]=split(u),[r,b,k]=split(v);if(r===s)throw Error("nonbipartite difference");return ((s?j-k:k-j)+m)%m;};
for(let s=0;s<2;s++)for(let a=0;a<k;a++){
 const u=id(s,a,0),A=old(u),B=second(u),ro=old(u,true),rn=second(u,true);
 if(A.size!==1875||B.size!==1875||ro.size!==147||rn.size!==147)throw Error("degree");
 for(const z of [ro,rn])if([...z].some(v=>split(v)[0]===s||split(v)[2]%q))throw Error("component");
 const X=[...A].filter(v=>!B.has(v)),Y=[...B].filter(v=>!A.has(v));
 if(X.length!==843||Y.length!==843||X.some(v=>banned.has(mod(u,v)))||Y.some(v=>banned.has(mod(u,v))))throw Error("difference");
 if(new Set(X.map(v=>mod(u,v))).size!==843||new Set(Y.map(v=>mod(u,v))).size!==843)throw Error("matching shifts");
 const M=new Set(A);for(const v of X)if(cutOld.has(mod(u,v)))M.delete(v);for(const v of Y)if(cutNew.has(mod(u,v)))M.add(v);
 for(const L of [A,B])if([...M].filter(v=>!L.has(v)).length+[...L].filter(v=>!M.has(v)).length!==843)throw Error("midpoint");
}
```
