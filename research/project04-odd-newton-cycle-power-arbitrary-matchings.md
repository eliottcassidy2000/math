# Odd-inventory Project 04: the matching is free to move

In the distinct native peak-two signed-histogram model, let g>h≥5 both be odd. The [exact rank/address frontier](https://github.com/eliottcassidy2000/math/blob/dbb37b60f17aee8384fcac3a90469ef8643844bf/research/project04-distinct-newton-budget-above-saturation.md) already gives the optimum. Here is a direct construction on the original odd cycle with a stronger freedom: **any** matching in the complement of the fixed cycle-power core works, not just a specially rerouted antipodal matching.

Take the graph on Z/g with offsets ±1,…,±k, k=(h−1)/2. Choose any matching M in the missing edges. At unmatched names take a singleton and at matched names take their pair. This always has exact distance h, total native rank hgd and R= g(h+1)/2−|M| distinct reports. In particular we do not need to select the matching for error correction; it is available for geometric or arithmetic constraints. The distance is exactly h because changing just one name changes exactly its h reports.

## Proper signed supports

Write S for the set of nonzero differences at a depth. Every crossing edge detects, and a same-sign edge wholly in S also detects.

If both shores have at least two vertices, the core alone has at least 2k+2 crossing edges. For an aperiodic shore every offset contributes at least two. If offset one contributes exactly two, S is one circular interval; offset two then contributes four because both shores have size at least two. Otherwise offset one contributes at least four. For a periodic shore of least positive period m, the word is repeated g/m≥3 times since g is odd and S is proper nonempty. Only offsets divisible by m have zero contribution. Each other offset contributes at least 2g/m, so the number of crossings is at least 2(g/m)(k−floor(k/m))≥3k>2k. The total is even, hence at least 2k+2.

If S is a singleton, its h incident reports detect. If its complement is a singleton, the core gives 2k crossings and it has a triangle wholly in S (three consecutive names avoiding the missing one). At least one edge of that triangle is same-sign.

## Full signed support

For g≥2h−1 the g consecutive triangles require ceil(g/2)≥h same-sign pairs: each core edge occurs in at most two of these triangles. Otherwise h+2≤g≤2h−3 (both parameters are odd). At most floor(g²/4) pair reports can cancel; singleton reports never cancel. The total report count is at least (gh+1)/2. Thus detections are at least (gh+1)/2−(g²−1)/4, a concave function of g. At endpoints h+2 and 2h−3 this equals (h²−1)/4 and (3h−3)/2, respectively, both at least h for h≥5.

## All optimal budgets and the reflected construction

The offset (g−1)/2 is a unit modulo g, so its edges form a Hamilton cycle in the missing graph. Any matching size 0,…,(g−1)/2 is possible. For a maximum matching exposing any chosen name, remove that name and alternate edges along the resulting even path. The construction is invariant under reflection about the exposed name. It directly supplies all rank-hgd address counts for odd g,h, without a cycle on g−1 names. Additional distinct pair reads give the previously established rank slope 2d. This does not handle noisy native arithmetic or provide descent.

## Archive transfers used to test the construction

- [Gilbreath’s XOR fault graph](https://github.com/eliottcassidy2000/math/blob/5ef17bbb6d1c32a4af1437b13440ca35387b8136/research/gilbreath-distinct-two-layer-xor-guards-all-boundaries.md): a proper cut really does detect a report in both models. The transfer stops at full support: XOR loses it, whereas the signed integer sum detects a monochromatic edge.
- [Rooted size change](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change): keep the exceptional name as an actual marked vertex. It is not an extra dummy inserted into an even-order bank.
- [Rule 30 endpoint Hall matchings](https://github.com/eliottcassidy2000/math/commit/1d4e0c316d067c5ae4715a14c8b7aea7bc133c15): the same separation between location constraints and coverage applies here literally once matching edges are restricted to admissible missing pairs. For a fixed allowed subgraph H the largest usable matching yields the least address count within this core family, g(h+1)/2−ν(H).

The replay enumerates all signed differences up to global negation for the displayed reflected banks at every odd 7≤g≤13, 5≤h<g; all ten distances equal h. The proof covers arbitrary matchings and all sizes.

```js
function audit(g,h){
 const E=[], k=(h-1)/2;
 for(let i=0;i<g;i++)for(let s=1;s<=k;s++)E.push([i,(i+s)%g]);
 const d=(g-1)/2;
 for(let j=1;j<g;j+=2)E.push([j*d%g,(j+1)*d%g]);
 if(E.length!==(g*h-1)/2||new Set(E.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join())).size!==E.length)throw Error("bank");
 let min=E.length, n=3**g;
 // Negating every sign does not affect detection; skip the larger half.
 for(let z=0;z<(n-1)/2;z++){
  let t=z;const x=[];
  for(let i=0;i<g;i++){x.push(t%3-1);t=Math.floor(t/3);}
  let v=+(x[0]!==0);
  for(const [a,b] of E){v+=+(x[a]+x[b]!==0);if(v>=min)break;}
  if(v<min)min=v;
 }
 if(min!==h)throw Error([g,h,min]);return min;
}
for(let g=7;g<=13;g+=2)
 for(let h=5;h<g;h+=2) console.log(g,h,audit(g,h));
```
