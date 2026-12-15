# Exact optimal noisy leaf banks when one support degree is two

Complete the degree-two cases of the [biregular leaf-bank rigidity law](https://github.com/eliottcassidy2000/math/blob/07356c5c2f910c6cafc0412d6dc535b92bb29101/research/bott-noisy-leaf-bank-biregular-rigidity-and-incidence-census_20261215.md). The shared-neighbor test acts on each shore separately. Degree two exposes the mark that the separate tests lose: **two disjoint support edges can simultaneously be cheap**. See also the atlas's [hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md).

The candidate is an edge of a simple bipartite support graph. Read a given leaf's membership in the unknown edge with multiplicity w(v); seek distance D≥2. The distance between two edges with a shared endpoint is the sum of the weights at their two other endpoints. For two disjoint edges it is the sum of their two edge weights, where an edge weight is the sum of its endpoint weights. We count named multiplicity arrays of minimum total cost, not sequences of reports.

## Cycle masks: squares, odd half-lengths, and even half-lengths

A connected (2,2)-regular mask is C_(2m), m≥2. Put D=2s or 2s+1. The exact number of optimal arrays is:

| mask | D=2s | D=2s+1 |
|---|---:|---:|
| square m=2 | (2s+1)^2 | 4(s+1)^2 |
| odd m | 1 | m^2 |
| even m≥4 | 1+2s(s+1) | 2s(s+1) |

The conflict graph on each shore is C_m (for m=2 it is K2) and every optimum must attain the separate-shore lower bounds: they are simultaneously achievable by the general law. If m is odd, rigidity forces w=s for the even distance. For the odd distance the maximum independent set of C_m has (m−1)/2 sites, with exactly m choices: its cyclic gaps between successive selected sites are all two except for one gap of three. The two choices of sets give m² arrays, and disjoint edge weights cannot sum to less than 4s, hence satisfy D.

For even m, on either shore the even-distance equality weights alternate s−a,s+a, with signed imbalance a in [−s,s] for a fixed named parity. At odd distance a maximum independent set of C_m is one of the two parity classes; its low weights alternate with the others as s−a,s+1+a for 0≤a≤s. These descriptions follow from the even-edge equalities and odd deficit layers of the [biregular law](https://github.com/eliottcassidy2000/math/blob/07356c5c2f910c6cafc0412d6dc535b92bb29101/research/bott-noisy-leaf-bank-biregular-rigidity-and-incidence-census_20261215.md); a zero deficit gives the usual two consecutive weights. All four parity combinations occur on support edges, and each of those four types is a matching of m/2 edges. Thus at m≥4 the lightest type contains two disjoint edges, and it is necessary and sufficient that twice its weight be at least D. In the even-distance case the lightest weight is 2s−|a|−|b|, giving |a|+|b|≤s and the diamond count. In the odd-distance case it is 2s−a−b, giving a+b≤s−1 and four independent choices of named low parities. In the square each type occurs only once, and a disjoint pair uses all four vertices. Such a pair has distance 4s or 4s+2 automatically, so no imbalance restriction remains.

For several cycle components retain exactly these local arrays, then compute the lightest support edge weight of each component. The two smallest such minima (from distinct components) must sum to at least D; this condition is necessary and sufficient, as all intercomponent candidate pairs are disjoint. For example, at D=3 one square has 16 optimal arrays and the disjoint union of two squares has only 80, not 256, at its own minimum cost 12. The local lightest weights 0,1,2 occur with multiplicities 4,8,4.

## One degree two and the other at least three: the subdivision rule

A connected (d,2)-regular support with d≥3 is obtained by subdividing every edge of a connected loopless d-regular multigraph H exactly once. The unsubdivided-shore conflict graph is the simple underlying graph of H; the other is the line graph, which is nonbipartite since the d edges at each vertex pairwise meet. On the subdivision shore with D odd, the low set is a maximum matching of H (edges of a multigraph are named).

If H is nonbipartite, rigidity on both shores classifies all arrays. If H is bipartite, its two parts are equal in size by regularity. At even D the original shore may use *all* 2s+1 signed imbalances, since the two subdivision endpoints already contribute 2s to the distance of any disjoint pair. The subdivision shore is uniform. At odd D, the original shore may use either named low part with deficit a=0,...,s−1, so for each maximum matching there are 2s arrays. An extreme deficit a=s leaves zero weights on the original low part. In this case every low subdivision weight lies on an edge incident with a zero, giving a support candidate of weight s. Candidates from two different matched edges of H are disjoint. Thus the extreme deficit is forbidden unless the maximum matching has size one. Conversely, with at most one such candidate, every other candidate has edge weight at least s+1 and no disjoint pair violates D. A d-regular bipartite multigraph has a perfect matching by Hall's condition (the d edges from a vertex set can only terminate within its neighborhood, with capacity d per neighbor), so the exception is exactly H on two original vertices, joined by d parallel edges. There it gives 2(s+1) arrays for each of the d possible one-edge matchings.

For instance, a subdivision of K_(3,3) has six maximum matchings, giving twelve optimal arrays at D=3, with budget 24. K_(2,3) as a support is the two-original-vertex exception and also has twelve arrays, but budget eight and a different origin for the imbalance.

## Replay against candidate pairs

The small census below enumerates nonnegative weights at the claimed optimal cost and tests all distances directly. A weight above D need not be considered at minimum cost, since reducing it to D preserves the constraints and strictly saves cost.

```js
function circ(m){return Array.from({length:2*m},(_,i)=>[i,(i+1)%(2*m)]);}
function enumBank(n,E,D,cost){
 let w=new Int32Array(n),count=0;
 const C=[];
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++)C.push(E[i].filter(x=>!E[j].includes(x)).concat(E[j].filter(x=>!E[i].includes(x))));
 const Q=Array.from({length:n},()=>[]);
 for(const c of C)Q[Math.max(...c)].push(c);
 function rec(j,rem){
   if(j===n){if(!rem)count++;return;}
   for(let x=0;x<=(j===n-1?rem:Math.min(D,rem));x++){
     if(j===n-1&&x!==rem)continue;
     w[j]=x;
     if(Q[j].every(c=>c.reduce((z,v)=>z+w[v],0)>=D))rec(j+1,rem-x);
   }
 }
 rec(0,cost);return count;
}
function predicted(m,D){
 const s=D>>1;
 if(m===2)return D%2?4*(s+1)**2:(2*s+1)**2;
 if(m%2)return D%2?m*m:1;
 return 2*s*(s+1)+(D%2?0:1);
}
for(let m of [2,3,4,5])for(let D of [2,3,4,5]){
 const s=D>>1,c=D%2?2*m*(s+1)-2*(m>>1):2*m*s;
 const actual=enumBank(2*m,circ(m),D,c);
 if(actual!==predicted(m,D))throw Error([m,D,actual]);
 console.log(m,D,c,actual);
}
const two=[...circ(2),...circ(2).map(e=>e.map(x=>x+4))];
const K23=Array.from({length:3},(_,i)=>[[0,2+i],[1,2+i]]).flat();
const K33sub=Array.from({length:9},(_,i)=>[[Math.floor(i/3),6+i],[3+i%3,6+i]]).flat();
for(const [n,E,c,expected] of [[8,two,12,80],[5,K23,8,12],[15,K33sub,24,12]])
 if(enumBank(n,E,3,c)!==expected)throw Error(n);
```

This is a fixed leaf-only model with fresh noise. It neither changes the clean repair problem nor transports the marked multiplication tensor.
