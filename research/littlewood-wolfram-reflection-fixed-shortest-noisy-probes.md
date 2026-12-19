# The reflection-fixed shortest Wolfram probes

The [arbitrary-width shortest-probe count](https://github.com/eliottcassidy2000/math/blob/7834b2403a865875578cc5e84c01de4b35b19655/research/wolfram-arbitrary-alphabet-shortest-probe-count.md) counts seeds up to translation. Track reflection as a second marked symmetry. At binary radius two there are exactly **4,480 palindromic shortest probes** protecting one flagged erasure (m=2, occupied span 58). Thus the 29,386,561,536 translation classes become **14,693,283,008** classes up to translation and reflection. At the same radius, m=4 (one wrong plus one flagged erasure) gives **122,996,880,000** reflection-fixed classes, at span 120. For odd m at either radius there are no fixed classes.

A shortest seed is a padded Euler walk using every nonzero neighborhood exactly m times. Reflection reverses the walk and reverses each neighborhood. When m is odd, all nonzero palindromic neighborhoods have odd multiplicity, but only one window can lie at the reflection center. There is more than one palindromic nonzero neighborhood at binary radius at least one, so no shortest seed is fixed.

For even m, a reflection-fixed seed is specified by its first half walk. It uses each palindromic nonzero neighborhood m/2 times. For each pair of mutually reversed nonpalindromic neighborhoods, it uses the two edge types a total of m times, without fixing their separate counts. The middle de Bruijn vertex is a palindrome. At any palindromic vertex, outgoing and incoming edges pair by reversal so the half-walk degree imbalance is even: each pair contributes 2x−m. Palindromic edge types at that vertex are loops and contribute zero. The walk starts at the all-zero vertex; it cannot end at a different palindromic vertex (imbalances ±1). Hence the first half is a **closed** walk at the all-zero vertex. Conversely any such closed walk meeting the orbit quotas gives exactly one reflection-fixed seed by appending its reflected reverse and removing the exterior padding. No additional division is needed.

The replay counts each half walk by its current vertex and remaining quota for each reversal orbit. Independent verification of the 4,480 case classified all 17 feasible balanced edge-multiplicity assignments and summed their rooted Euler counts with the directed matrix-tree theorem. The 4,480 figure is a self-converse count for this probe graph, not a count of tournament types.

```js

function halfWalk(k,m){
 const V=1<<k,E=2*V,slots=new Int32Array(E),rad=[],weight=[];
 const rev=w=>{let x=0;for(let i=0;i<=k;i++,w>>=1)x=2*x+(w&1);return x;};
 let p=1,R=0;
 for(let e=1;e<E;e++){const f=rev(e);if(f<e)continue;const z=e===f?m/2:m;
  slots[e]=slots[f]=rad.length;rad.push(z+1);weight.push(p);R+=z*p;p*=z+1;
 }
 let memo=new Map();
 function go(v,r){
  if(!r)return BigInt(!v);const key=v+r*V;
  if(memo.has(key))return memo.get(key);
  let ans=0n;
  for(let s=0;s<2;s++){const e=2*v+s;if(!e)continue;const i=slots[e],w=weight[i];if(Math.floor(r/w)%rad[i])ans+=go(e%V,r-w);}
  memo.set(key,ans);return ans;
 }
 const n=go(0,R);return {n:String(n),memo:memo.size};
}
for(const [k,m] of [[2,2],[2,4],[4,2],[4,4]])console.log({k,m,...halfWalk(k,m)});
```
