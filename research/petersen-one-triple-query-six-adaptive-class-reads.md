# One three-scale query changes the Petersen class budget

The [eight-read class game](https://github.com/eliottcassidy2000/abstract-structures/blob/2628fc834b3807f3c9c09bfedfa585147532cab8/abstract-concepts/three-to-five-moore-pentagon-edge-read-fault-budget.md) hides one vertex of Petersen and asks which pentagon contains it. Each edge is a distinct available incidence query, and one report may be wrong. Inspired by the [third-strip overlap](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md), **add one** known support of size three, queried at most once. Exact results:

| Support of extra query | Fixed | Adaptive |
| --- | ---: | ---: |
| Same pentagon, remaining pair adjacent | 7 | 6 |
| Same pentagon, remaining pair nonadjacent | 8 | 6 |
| Mixed between the two pentagons | 8 | 7 |

All 15 base queries remain available. This does not presume that an actual 30-wrap template has all of them, or that its literal response baselines match the incidence vectors. The [physical CRT realization](https://github.com/eliottcassidy2000/math/blob/7173975df62129a221c2506b8a806fd1023525cc/research/collatz-literal-merger-products-realize-finite-query-matrices.md) can specify the full table response at an uncapped aperture. The [local edit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) motivates classifying reads by their full support, not the pair that first suggested them.

## Fixed proof

Sum the distances over five paired spoke endpoints; each is at least 3. Each base read contributes at most 2 and the added read at most 3. Six queries cannot reach 15. If seven work, they include the triple, no spokes, and every paired distance is exactly 3. The triple cannot contain a spoke, since that counts as zero from the two endpoints of the same pair. If it is mixed and contains opposite-shore vertices from distinct pairs, the two crossed opposite-class distances on those pairs sum to at most 4: the total four weights is 6 from the paired distances and the common triple subtracts at least two. That contradicts both crossed distances being at least 3.

Put the same-shore triple in A. All chosen queries are now monochromatic. If x and y are the minimum weights in A and B, x+y≥3. The total 15 weights force x+y=3 and constant weight within each shore. A has odd total weight, B even, so x is odd. The possibility x=3 would need six A edges in addition to the triple; there are only five. Thus x=1 and y=2. This forces all five B edges and exactly one A edge, whose endpoints complement the triple. Conversely that bank works; eight queries are always available from the base game.

## General odd-cycle criterion and count

For two disjoint cycles of common odd length n=2k+1≥5 joined by any matching of their vertices, the base fixed cost is (3n+1)/2. One added three-support lowers this by one **if and only if** it lies in one class and the three cyclic gaps between its vertices in that class's rim are all odd. The same pair-distance sum forces every paired distance to be 3 at the lower cost; the crossed-pair argument excludes mixed triples. As above, parity forces the triple's class to have weight 1 everywhere, since covering that class at weight 3 by a triple and (3n−3)/2 of its rim edges would require more than n edges. The other rim must be fully read. The vertices not in the triple must therefore be perfectly matched along the first rim; its three remaining paths have even vertex counts exactly when the three original gaps are odd.

Of the binom(n,3) triples on one rim, precisely n/3 · binom(k+1,2) hit this target: choose a first marked vertex and write the gaps as 1+2a, 1+2b, 1+2c, with a+b+c=k−1, then divide by the three choices of the first mark. This is five triples on the pentagon, fourteen on the heptagon, and asymptotically one quarter of all rim triples. The calculation does not assume a uniform distribution of physically attainable third-strip supports.

## Adaptive certificate

This checks all 120 three-vertex supports separately, with no symmetry assumption. The x,y masks track feasible hidden vertices at exactly zero and exactly one discrepancies. The first two or three tested depths bracket the claimed minimum, since padding a budget does not turn a winning decision tree into a loss. Tested counts: 20 same-shore supports give 6; all 100 mixed supports give 7.

```js
function solve(tri,d){
 const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);E.push(tri);
 const M=E.map(e=>e.reduce((m,i)=>m|1<<i,0)),memo=new Map();
 function go(q,x,y,k){const z=x|y;if(!(z&31)||!(z&992))return true;if(!k)return false;
 const key=(((q*1024+x)*1024+y)*8+k);if(memo.has(key))return memo.get(key);
 for(let v=q;v;v&=v-1){const b=v&-v,s=M[31-Math.clz32(b)],r=q^b;
 if(go(r,x&~s,(y&~s)|(x&s),k-1)&&go(r,x&s,(y&s)|(x&~s),k-1)){memo.set(key,true);return true}}
 memo.set(key,false);return false;}
 return go(65535,1023,0,d);
}
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++){
  const n=(i<5)===(k<5)?6:7;
  if(solve([i,j,k],n-1)||!solve([i,j,k],n)) throw Error([i,j,k,n]);
}
```
