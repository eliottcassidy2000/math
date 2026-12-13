# Cactus supports: primitive trace coefficient, valuation, and named layer cost

This extends [Euler's bouquet](https://github.com/eliottcassidy2000/math/commit/f0f8b277baedc98ff54d1e15f645574f70fcc07d) to an arbitrary connected simple cactus H with no bridges and at least one cycle. Let c be its number of cycles, e its edge count, and b_v the number of cycles through v. Use named tournament comparison bits as in the [trace degree theorem](https://github.com/eliottcassidy2000/math/commit/c68839755f4d29204ede0d3f7bff6ad7a3d62231). Let P_e count primitive length-e closed walks modulo starting-point rotation. The squarefree H-edge coefficient in P_e is

    0                                             if any cycle is odd;
    ± 2^c ∏_v (b_v−1)!                            otherwise.

In the all-even case, the exact named path layer cost is max(2,max_v b_v). Thus two odd cycles can kill a coefficient even when their total length is even, and in the nonzero case precision and layer depth depend on different statistics of the block tree.

## Count and signed cancellation

A closed walk producing the full H monomial must use each of the e edges exactly once. It is primitive. An Euler walk orients each cactus cycle consistently: peel leaf cycles, where every vertex away from the attachment forces continuation, then induct. For a fixed cycle orientation, the transition from incoming to outgoing arc at v is a permutation of the b_v incident cycle names. It must be a single cycle: deleting v separates its incident petals, so two permutation orbits could never join outside v. Conversely if all local permutations are single cycles they generate one global circuit. Remove a leaf cycle and splice its name out of the attachment permutation. Induction gives one circuit on the remainder; re-insertion inserts the removed directed excursion into it without splitting it. There are therefore ∏_v (b_v−1)! primitive circuits for each choice of cycle orientations.

Reversing an individual ℓ-cycle changes the comparison-monomial sign by (−1)^ℓ, while its multiplicity remains the same. Sum the independent factors over the cycle orientations. This proves the formula without an assumption about a selected orientation or root.

For a prime-power return layer with e=u p^a, p not dividing u, use the normalized difference [tr(A^e)−tr(A^(e/p))]/p^a for a≥1. At the full H monomial, the shorter trace is absent and each primitive circuit contributes e starting positions, so the normalized coefficient is u times the displayed primitive coefficient. For odd p its valuation is ∑_v v_p((b_v−1)!), and at p=2 it is c+∑_v v_2((b_v−1)!). For example a chain of even cycles is a unit at every odd p, whereas concentrating the same cycles at one hub introduces a factorial.

## Sharp named layer construction for all-even cycles

Let B=max(2,max_v b_v). Degree gives the b_v lower bound; a cycle itself needs at least two linear forests. Root the cycle-incidence tree at a vertex, omitting its degree-one vertex nodes if desired. Assign each even cycle a pair of distinct colors and alternate those colors around it. At the root, use consecutive pairs in a cyclic ordering of the B colors; each color is used on at most two cycles. At a nonroot vertex reached on an already colored cycle with colors (a,b), order the B colors with a,b consecutive and delete pair (a,b) from the cyclic list. The remaining B−1 pairs use each of a,b at most once and all other colors at most twice. Use any needed subset for child cycles. At every vertex a color has degree at most two. Every simple cycle of the cactus is one of its original cycles and none is monochromatic, so each color is a disjoint union of paths. Both bounds agree.

## Archive ledger

- [November divisor/aliquot tree chart](https://github.com/eliottcassidy2000/math/blob/a0fc749f8ad3052300ff9f96f1240e713ce2982d/05-knowledge/results/session167_recurring_structures_20261103/aliquot/NOTE.md): compositions indexed by a rooted incidence tree can keep factor data inside a common path-profile fiber. Here it is the transition permutation at an articulation, not a divisor or Hamilton count, that factors.
- [July oriented-spanning-tree switching sum](https://github.com/eliottcassidy2000/math/blob/bbc91d542dde5dfcf6bd2976c180877979c0e3b1/01-canon/theorems/THM-1460-oriented-spanning-tree-switching-sum.md): isolate orientation multiplicity before averaging. In this trace coefficient signed orientation pairing can give exact cancellation, unlike the unsigned switching sum.
- [August fixed-fifty four-petal atlas](https://github.com/eliottcassidy2000/math/blob/f5a208cc5eee34e21dd78b15f99510a2277ee3d2/01-canon/theorems/THM-4240-fixed-fifty-twenty-two-label-four-petal-haar-chart.md): distinguish the named multi-petal test from data on its separate petals. Its overlap geometry does not give a cactus factorization.

## Literal circuit replay

This enumerates rooted-at-one-edge representatives of every Euler circuit in 120 finite cactus charts (mixed and all-even cycles, different attachments), and compares both unsigned and signed counts.

```js
const fac=n=>{let r=1;for(let i=2;i<=n;i++)r*=i;return r};
function test(sizes,parents){
  const E=[],C=[],V=[0],used=[];
  for(let i=0;i<sizes.length;i++){
    const p=parents[i]%V.length, vs=[p];
    for(let j=1;j<sizes[i];j++){vs.push(V.length);V.push(V.length);}
    for(let j=0;j<vs.length;j++)E.push([vs[j],vs[(j+1)%vs.length]]);
    C.push(vs);
  }
  const adj=V.map(v=>E.flatMap(([x,y],i)=>x===v?[[y,i,v<y?1:-1]]:y===v?[[x,i,v<x?1:-1]]:[]));
  let sum=0, unsigned=0;
  function walk(v,to,k,sign){
    if(k===E.length){if(v===to){sum+=sign;unsigned++;}return;}
    for(const [u,i,s] of adj[v])if(!used[i]){used[i]=1;walk(u,to,k+1,sign*s);used[i]=0;}
  }
  const [x,y]=E[0];used[0]=1;walk(y,x,1,x<y?1:-1);walk(x,y,1,y<x?1:-1);
  const want=2**sizes.length*adj.reduce((a,l)=>a*fac(l.length/2-1),1);
  if(unsigned!==want||Math.abs(sum)!==(sizes.some(s=>s%2)?0:want))throw Error("coefficient");
}
for(let m=1;m<=6;m++)for(let j=0;j<20;j++){
 const P=Array.from({length:m},(_,i)=>j%4===0?0: ((i+1)*(12*j+43))%47);
 const S=Array.from({length:m},(_,i)=>j%3===0?4:3+(i+j)%4);
 test(S,P);
}
```
