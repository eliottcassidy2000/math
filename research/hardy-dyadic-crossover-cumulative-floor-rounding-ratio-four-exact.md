# Floor-rounding a marked planar frontier removes smaller dyadic scales

This strengthens the [ordered three-state frontier search](https://github.com/eliottcassidy2000/math/commit/b63c08f0c41fc8d7e6e3e998c8d3661f513ea2c4) beyond ratio two. In any acyclic plane cubic pure-dyadic crossing box of unequal terminal weights U=mV and V (integer dyadic m), the minimum number of cubic sites is unchanged if **all internal weights are required to be at least V**. Moreover the exact minimum at ratio four is **22 cubic sites**, versus ten at ratio two. This allows all arbitrarily smaller dyadic weights in the original problem.

## Rounding lemma

Choose one lift for each H-only, L-only and both-on state. As in the previous proof, take their union, suppress degree-two sites, add common exterior source and sink, and sweep the resulting plane st-DAG in an upward embedding. Each directed frontier edge has a weight and a three-coordinate indicator vector of the states in which it is selected. Splits and merges are the complete ordered local rewriting rules.

Normalize V=1. At each frontier take the cumulative vector heights h_j, the sum of the three-state weighted vectors of all lanes up to j, starting h₀=0. Apply floor **coordinatewise** to every h_j. The rounded vector on a lane is floor(h_j)−floor(h_(j−1)). Then:

* For a lane of weight an integer power of two ≥1, a coordinate difference is either 0 or that integer, and floor commutes with adding that integer. The lane is unchanged, even if the preceding height has fractional coordinates.
* For a lane of weight <1, each coordinate difference rounds to 0 or1. Thus it becomes a unit lane with some subset of the old activity mask, or vanishes if the rounded mask is empty.

Across an original elementary split the endpoint heights are unchanged, since the children sum to their parent; the inserted intermediate cumulative height lies coordinatewise between the endpoints. The rounded vectors therefore add exactly. If this split and its children have integral weights it is the original dyadic split. Otherwise the parent weight has rounded to a unit vector (including the 1→1/2+1/2 case); both children are binary unit vectors of disjoint masks, or one/both vanish. With two nonempty children this is an ordinary equal-unit split, and with fewer it requires no cubic vertex. The same applies to merges by reversing. This constructs a rounded ordered word trajectory with no more cubic moves. All terminal weights and marks are unchanged, because their boundary cumulative heights are integers. Any redundant empty-mask lanes have disappeared.

Realize the rounded sequence in an increasing planar strip. All three named successful boundary words remain achievable. Since the two terminal weights differ, total conserved boundary mass alone rules out every swapped or unmatched output: UΔx+VΔy=0 has only Δx=Δy=0 for binary differences. The strip remains acyclic, so no hidden zero-boundary circulation. Thus a correct unequal crossover with subunit scales always yields another correct one of no larger cubic size using no subunit scales. The reverse inequality is trivial by inclusion of allowed gadgets. This is an existence/size theorem, not preservation of internal selection multiplicities; nor does total boundary mass certify names when weights repeat.

This is a simultaneous rounding of **cumulative** face/frontier heights, not independent rounding of each edge. Three independent per-edge rounding choices would not preserve local conservation.

## Exact ratio-four replay

Now the normalized heavy and light terminal weights are 4 and 1, activity masks 5 and 6. In the exhaustive word search forbid a split into halves when exponent e=0; all other disjoint-mask and carry split/merge moves are allowed. Bidirectional breadth-first search through radius eleven at both ends gives equal layer sizes:
```
1,5,16,55,151,334,630,1082,1671,2324,2907,3337.
```
There are 102 meeting words at minimum distance 22. Thus no trajectory of length at most21 exists, and the known four-track rotation of length 6·4−2=22 attains the exact count. The rounding lemma lifts this lower bound from the integral lane search to all pure dyadic acyclic planar cubic boxes, including those that use subunit weights.

Standalone replay (change a=2 to a=1 for ratio two):
```js
const a=2,start=a+":5,0:6",goal="0:6,"+a+":5";
function neighbors(s){
 const x=s.split(",").map(z=>z.split(":").map(Number)),out=[];
 const fmt=t=>t.map(z=>z.join(":")).join(",");
 for(let i=0;i<x.length;i++){
  let [e,m]=x[i];
  if(e>0)out.push(fmt([...x.slice(0,i),[e-1,m],[e-1,m],...x.slice(i+1)]));
  for(let u=(m-1)&m;u>0;u=(u-1)&m)
   out.push(fmt([...x.slice(0,i),[e,u],[e,m^u],...x.slice(i+1)]));
  if(i+1<x.length){let[f,n]=x[i+1];if(e===f){
    if(m===n)out.push(fmt([...x.slice(0,i),[e+1,m],...x.slice(i+2)]));
    if(!(m&n))out.push(fmt([...x.slice(0,i),[e,m|n],...x.slice(i+2)]));
  }}
 }
 return out;
}
function bfs(s,max){
 let D=new Map([[s,0]]),L=[s],counts=[1];
 for(let i=1;i<=max;i++){
  let N=[];for(let u of L)for(let v of neighbors(u))if(!D.has(v)){
   D.set(v,i);N.push(v)
  }L=N;counts.push(L.length);
 }
 return {D,counts};
}
let S=bfs(start,11),T=bfs(goal,11),min=Infinity,meet=0;
for(let[u,d] of S.D)if(T.D.has(u)){
 let z=d+T.D.get(u);if(z<min){min=z;meet=0}if(z===min)meet++;
}
console.log(S.counts,T.counts,min,meet);
if(min!==22||meet!==102)throw Error("bad frontier distance");
```

The rounded grammar gives a concrete finite optimization program for the conjecture that six m minus two is optimal for every dyadic ratio m. Only m=2,4 are established here; no general minimum asserted.

Archive bridges:
- [Four-zero curried Pascal boundary](https://github.com/eliottcassidy2000/math/commit/fc9d398fc3355d1f7844c5ad36219fa55f32d602): the whole cumulative response, not its separate increments, retains the deterministic relation.
- [Centered cusp quadrature transcendence dichotomy](https://github.com/eliottcassidy2000/math/commit/b6a78d75bcafc36c206bace36aa324d4c3152850): coherent rounding at a boundary must respect the underlying global invariant.
- [Mixed-radix necklace readout](https://github.com/eliottcassidy2000/math/commit/d87e03e27d2461c3261e1d6cb21d94c74c4f0354): round the actual cumulative address rather than independent digits.
- [Old four-scenario dual triangulation](https://github.com/eliottcassidy2000/math/commit/bf58eba4abe8bcb27371808ceb079743c4ca640c): all three nonzero word heights are simultaneous named coordinates.

This is a structural result about pure-dyadic weighted balance, not an assertion that its gadgets are actual J-realizable tournaments.
