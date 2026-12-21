# One-wrong-read equal-count parity banks from triangles

The [equal-count Pascal read](https://github.com/eliottcassidy2000/math/blob/837553fc65df77df277fcef7b12c9cb7d1c15c5e/research/hardy-gilbreath-equal-count-optimal-width-and-cyclic-bank.md) at the sharp width d=2^v₂(a+1) returns the XOR of the retained optional bits plus a common unknown offset. Take d=2 and t≥10 optional points. Use a fixed bank of distinct retained pairs, with at most one answer flipped. The exact optimum for recovering all adjacent XORs is **ceil(3t/2)** physical tape reads. The same result holds at d=t−2 when that is the sharp width: read the complements of the same pairs and absorb the XOR of all optional values into the offset.

## Two graph conditions

A pair is an edge of a graph on the t positions. The word for unknown x and c has edge coordinate x_i+x_j+c over F₂. A comparison between two possibilities, with offset difference zero, gives an edge cut. With offset difference one, it gives the complement of an edge cut. A sufficient condition for correcting one wrong answer is that every nontrivial cut has ≥3 edges and every cut leaves ≥3 edges uncut. Then different relative bit strings are at distance ≥3 for all offsets. In fact both graph conditions are necessary here: the two offsets on the same relative bit string differ on every edge, while any nontrivial cut of size ≤2 or co-size ≤2 gives ambiguous distinct relative strings. The co-size condition is a robust nonbipartiteness test, not a connectivity test.

A cut isolating a single position forces its degree ≥3. Hence any such bank needs at least ceil(3t/2) edges.

## Sharp construction

Start with K₄ and replace each of three distinct original vertices by a triangle, assigning its three former neighbors bijectively to the three new ports. This gives a simple cubic ten-vertex graph with three disjoint triangles. Triangle replacement preserves 3-edge-connectivity: a cut that does not split the triangle descends to the original graph. A cut splitting it already crosses two triangle edges. If there were no other crossing, orient the cut with exactly one triangle vertex on the inside. The old vertices on that side give an original cut of size at most one. There is at least one such vertex (the port's external neighbor) and the original replaced vertex lies outside, a contradiction. Every cut leaves at least one uncut edge in each marked triangle.

For larger even t replace an unmarked vertex by a new triangle as often as needed. For odd t, take the even construction at t−1, subdivide an edge outside the three marked triangles, then connect the new vertex to any old vertex other than either endpoint of the subdivided edge. This adds two edges, preserves all three triangles, and does not shrink any old nontrivial cut; a cut separating only the new vertex has size three. The handshaking bound is met in both cases.

Decoding can find the unique relative string admitting at most one disagreement. Equivalently, try each candidate erroneous edge (and the no-error case). On the remaining graph choose c using the parity around an odd cycle, then integrate x along a spanning tree and check the remaining edges. Deleting one edge leaves both a connected graph and an odd cycle; minimum distance gives uniqueness. This recovers the binary reports only. It does not recover integer heights or certify overflow.

## Small constructive replay

```js

function bank(t){
 let E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],n=4;
 function expand(v){
 let incident=E.filter(e=>e.includes(v)).map(e=>e[0]===v?e[1]:e[0]);
 if(incident.length!==3)throw Error("degree");
 E=E.filter(e=>!e.includes(v));let x=n++,y=n++;
 E.push([v,x],[x,y],[y,v],[v,incident[0]],[x,incident[1]],[y,incident[2]]);
 }
 while(n+1<t||n<t&&t%2===0){expand(n===4?0:n===6?1:n===8?2:3);}
 if(n<t){let [u,v]=E.splice(E.findIndex(e=>e.includes(3)),1)[0],z=n++;let w=0;while(w===u||w===v)w++;E.push([u,z],[v,z],[w,z]);}
 return E;
}
for(let t=10;t<=18;t++){let E=bank(t),cnt=E.length,min=cnt,bip=cnt;
 for(let x=0;x<1<<(t-1);x++){let d=E.reduce((s,[i,j])=>s+(((x>>i)^(x>>j))&1),0);if(x)min=Math.min(min,d);bip=Math.min(bip,cnt-d);}
 if(cnt!==Math.ceil(3*t/2)||min!==3||bip<3)throw Error([t,cnt,min,bip]);}

```
