# The exact sparse A203069 clock obstruction slope is 1/8

For S={0,1,3,6,7,10,12,13,15,18,21}, any covering of the cyclic clock Z/n by translates S+K has at least ceil(n/8) starts. This determines the minimum slope in [Euler's extremal-obstruction clock calculation](https://github.com/eliottcassidy2000/math/commit/12a04508da15c1edd98f0dc99e522faf81b8eb4c): the smallest deletion-minimal cover has size n/8+O(1). On multiples of eight the lower bound is exact. This is about one obstructing residue clock after normalization, not about an actual prime cluster, the maximum minimal-cover slope, or an exact formula for all residues of n.

## Three-gap compression and a dual certificate

Lift the start set periodically to the integers and consider consecutive starts, with the current start at 0 and the next at distance g>0. Necessarily g≤22: otherwise 22 is after every offset of the current and earlier translates and before the next start. Let the three most recent preceding gaps, starting with the closest, be a,b,c. The four known starts have look-back offsets 0,a,a+b,D=a+b+c. Any earlier start has look-back at least D+1.

For any integer x with max(0,21−D)≤x<g, no earlier-than-listed start can reach x. No future start can reach x because all offsets are nonnegative. Thus at least one of x,x+a,x+a+b,x+D belongs to S. This necessary condition gives a directed graph on the 22³ recent-gap triples. It is a relaxation, so a potential certificate on it applies to every genuine cover.

Give an edge for the next gap g weight g−8. The replay builds an integer potential h satisfying h(v)−h(u)≥g−8 on **every** edge by a few rounds of relaxation, then checks all the inequalities. Around the cyclic gap word the left-hand side telescopes to zero, so n−8|K|≤0. The finite check is the certificate; it does not need a claim about eventual convergence of the relaxation. Periodic lifting works even when the start set has fewer than four elements.

For the converse, S surjects modulo 8. Hence starts at all multiples of 8 cover the integers and give the exact cyclic cover on multiples of 8. For other n retain those starts in [0,n), patch only possibly uncovered residues in the first 21 positions, and optionally delete redundant starts. By the lower bound this is n/8+O(1), and a minimum-cardinality cover is necessarily deletion-minimal. Transport to a sufficiently large prime clock uses the same affine normalization as [Euler's sparse and dense constructions](https://github.com/eliottcassidy2000/math/commit/4fefc496e1e1accc6262635d241f57d7e7776644).

```js
const S=new Set([0,1,3,6,7,10,12,13,15,18,21]);
const N=22, n=N**3, E=[];
for(let u=0;u<n;u++){
  let x=u, d=0;
  const offsets=[0];
  for(let i=0;i<3;i++){d+=x%N+1;x=Math.floor(x/N);offsets.push(d);}
  let cap=N;
  for(let x=Math.max(0,21-d);x<N;x++)
    if(!offsets.some(t=>S.has(x+t))){cap=x;break;}
  for(let g=1;g<=cap;g++)E.push([u,(u*N+g-1)%n,g]);
}
const h=new Int32Array(n);
for(let pass=0;pass<7;pass++)
  for(const [u,v,g] of E)h[v]=Math.max(h[v],h[u]+g-8);
let max=0;
for(const z of h)max=Math.max(max,z);
if(E.length!==45056||max!==14||E.some(([u,v,g])=>h[v]<h[u]+g-8))
  throw Error("invalid dual certificate");
if(new Set([...S].map(x=>x%8)).size!==8)throw Error("upper");
console.log({states:n,arcs:E.length,maxPotential:max});
```
