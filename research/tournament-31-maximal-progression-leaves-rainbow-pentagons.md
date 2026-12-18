# Every extremal progression clock leaves a rainbow pentagon

In each [155-edge doubling clock](https://github.com/eliottcassidy2000/math/blob/cc61b1980732eba5cf4ad3d2928d9ae5d38edf51/research/tournament-31-progression-clock-independence-50.md), every packing of 50 progression triangles leaves **one pentagon with one edge from each distance**. Consequently it uses exactly ten progression triangles per step. The known single pentagon witness is not an artifact of choosing a symmetric packing.

## Five unused edges force all five distances

The clock host graph is 10-regular. Removing pair-disjoint triangle edges subtracts even degree at every vertex. Thus its five leftover edges are an even simple graph. Such a graph decomposes into edge-disjoint simple cycles; each has at least three edges, so the graph must be a single 5-cycle.

For step classes indexed by d_i=2^i, give an uncovered edge weight w_i=(-2)^i mod 33. The five leave weights sum to 11 mod 33, by the per-step inventory equations from the linked capacity proof. Enumerating five-term nonnegative occupancy vectors with this total gives three possibilities up to cyclic rotation:

    (1,1,1,1,1), (0,0,1,1,3), (0,0,3,0,2).

The ten nonrainbow vectors have no closed walk with those step counts. To verify it, multiplication by 2 shifts the steps, so the two displayed vectors suffice. For the first, a candidate total is ±4±8+16j with j∈{−3,−1,1,3}; modulo 31 the last term is in {14,15,16,17}, none of which cancels ±4±8. For the second, a candidate total is 4j+16k with j∈{−3,−1,1,3}, k∈{−2,0,2}; here 16k ≡−1,0,1, so the sum cannot vanish. The occupancy-vector enumeration is small and reproduced below.

For a rainbow cycle, orient its sequence of steps. The integer sum of the five signed powers has magnitude ≤31. It cannot be zero (it is odd), so it is ±31, which requires every sign to agree. Each choice of a vertex and an ordering of the five positive powers gives one such circuit, with no repeated vertex since no proper positive subsum is 0 mod 31. Each unoriented cycle is counted five times in its positive walk direction. There are exactly 31·4! = 744 possible rainbow **candidate** leaves; we do not claim every one is realizable.

Finally an uncovered count of one at every distance gives 2k_i+k_(i−1)=30. The unique rational solution of this odd cyclic system is k_i=10 for each i. This strictly constrains every physical packing, not just an averaged inventory.

```js
const W=[1,-2,4,-8,16], found=[];
function enumL(L,left){
 if(L.length===4){const x=[...L,left];
  if((x.reduce((s,v,i)=>s+v*W[i],0)-11)%33===0)found.push(x.join(""));
  return;
 }
 for(let i=0;i<=left;i++)enumL([...L,i],left-i);
}
enumL([],5);
const rot=x=>x.map((_,i)=>[...x.slice(i),...x.slice(0,i)].join(""));
const want=new Set(["11111",...rot([0,0,1,1,3]),...rot([0,0,3,0,2])]);
if(found.length!==11||found.some(x=>!want.has(x)))throw Error("wrong leave inventory");
```

The theorem does not say that three arbitrary chosen pentagon leaves are vertex-disjoint or that their union contains no legal triangle. It characterizes the individual extremal clock leaves.
