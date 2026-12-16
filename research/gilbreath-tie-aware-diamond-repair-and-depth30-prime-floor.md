# Ties contract the signed Gilbreath dual; real depth-30 cones still need repair

An odd-prime Gilbreath cone cannot in general be made a flat Pascal operator by rescaling its vertices. The [flatness test](https://github.com/eliottcassidy2000/math/blob/de58a863710894a7262151857c5c79115e22edb2/research/littlewood-gilbreath-odd-prime-flat-cones-pascal-floor.md) decides when the cost is zero, and the [fixed-sign dual repair](./gilbreath_odd_lift_minimum_pascal_repair_dual_matching_20261214.md) prices a frozen chamber. Here the signs at **equal parents** are chosen to minimize repair cost too. The new rule retains all fixed nonzero comparisons.

For each tie, add one **zero-cost auxiliary edge** to the planar dual of the cone. Its endpoints are the two non-common faces in the two dual edges corresponding to the tied vertex's incoming primal edges. If those endpoints coincide, the auxiliary loop may be discarded. Then the exact weighted repair cost is the minimum dual T-join on this augmented graph. Equivalently contract all zero auxiliary edges, transfer the charge of each face by addition mod 2 to its contracted component, and solve the ordinary shortest-path pairing. The outer face remains part of the graph.

Indeed the two incoming edges share one face on the inside of their wedge (possibly the outer face), so the boundary of flipping both is exactly the pair of stated endpoints. The augmented edge encodes that free simultaneous flip, not two independent free flips. Fix all ties provisionally positive, then compare any feasible augmented T-join to the resulting face charges. Its ordinary edges are actual paid repairs; its auxiliary edges pick new tie signs. After the two choices, the residual face charges vanish, so the remaining difference is a vertex gauge, by integration along a spanning tree. The argument also proves the converse. Allowing arbitrary invertible scalar gauges instead of signs cannot improve the cost: on any set of satisfied edges the required vertex ratios are signs, so the same satisfied edges can be retained with sign gauges by fixing a sign at one root of each connected component. This is about an operator, not the residues of a particular folded row.

The free-edge contraction is the sign counterpart to [retaining the correct marked address for gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/8144e117fc3c2608961d14dc978f547fb43c911d/concepts/guarded-computation/prime-wheel-exact-boundary-monoid-and-streaming-states.md). It also explains why [worlds sharing dyadic XOR constraints](https://github.com/eliottcassidy2000/math/blob/3df24b8004bf6d87c5c53b95dc850b5f3440b217/research/gilbreath-dyadic-anchor-graphic-matroid-and-fano-boundary.md) do not automatically share an odd-prime operator: here the graph carries signs that disappear in characteristic two.

## Finite consecutive-prime test

For consecutive odd-prime half-gaps through 2,000,000, count unit edge repairs. The exact minimum distributions at depth five (counts indexed by cost 0 through 6) are:

- All ties arbitrarily positive: (33, 403, 4036, 26870, 66321, 36874, 14389).
- Joint minimization over ties and gauges: (65, 940, 7877, 35267, 62376, 31342, 11059).

The optimum improves in 27,450 cases. A saving of three occurs in 47, for example at starting prime 239 with half-gaps (1,5,3,3,3,1): cost five becomes two.

At depth 30 use 21 edge-disjoint depth-five cones. In slab d=0,5,…,25, start cones at offsets 0,5,…,30−d−5. Adjacent cones share at most a vertex within a slab, and distinct slabs only share boundary vertices. Any full repair must restrict to a feasible repair of each subcone, so the sum of their **tie-aware** minima is a lower bound. In all 148,901 depth-30 cones of this finite scan, that lower bound is at least **42**. The largest lower bound in this particular packing is 94; neither 42 nor 94 is claimed sharp for the true full-cone optimum. This quantifies a finite sign obstruction to using the unsigned Pascal transfer at odd primes. It does not bound odd-prime divisibility runs or prove anything uniform about actual prime signs.

## Exact replay

Faces are indexed by their two middle vertices. Their incidence masks omit the outer coordinate, which is recovered by parity. Projecting modulo the span of tie masks implements the free contraction; breadth-first traversal in the remaining syndrome space computes exact paid distance. The depth-30 test uses only the depth-five decoder.

```js
function model(t){
 const edges=new Map(),gates=[],edge=(r,i,p)=>{let z=r+":"+i+":"+p;if(!edges.has(z))edges.set(z,0);return z;};
 for(let r=1;r<=t;r++)for(let i=0;i<=t-r;i++)gates.push([r,i,edge(r,i,0),edge(r,i,1)]);
 let F=0;for(let r=1;r<t;r++)for(let j=0;j<t-r;j++){
 for(const a of [edge(r,j,1),edge(r,j+1,0),edge(r+1,j,0),edge(r+1,j,1)])edges.set(a,edges.get(a)^(1<<F));
 F++;
 }
 const gen=[...new Set(edges.values())].filter(Boolean),gs=gates.map(([r,i,u,v])=>[r,i,edges.get(u)^edges.get(v)]);
 const cache=new Map;
 function metric(mask){
  if(cache.has(mask))return cache.get(mask);
  const piv=new Int32Array(F);
  function reduce(z){for(let i=F-1;i>=0;i--)if((z>>i&1)&&piv[i])z^=piv[i];return z;}
  for(let a=0;a<gs.length;a++)if(mask>>a&1){let z=reduce(gs[a][2]);if(z)piv[31-Math.clz32(z)]=z;}
  const G=[...new Set(gen.map(reduce))].filter(Boolean),dist=new Int8Array(1<<F).fill(-1),q=[0];dist[0]=0;
  for(let i=0;i<q.length;i++)for(let g of G){const z=q[i]^g;if(dist[z]<0){dist[z]=dist[q[i]]+1;q.push(z);}}
  const f=z=>dist[reduce(z)];cache.set(mask,f);return f;
 }
 return {gs,metric};
}
const Z=2000000,C=new Uint8Array(Z+1),P=[];
for(let p=2;p*p<=Z;p++)if(!C[p])for(let x=p*p;x<=Z;x+=p)C[x]=1;
for(let p=3;p<=Z;p+=2)if(!C[p])P.push(p);
const rr=[Uint16Array.from(P.slice(1),(q,i)=>(q-P[i])/2)];
for(let r=1;r<=30;r++){const a=rr.at(-1);rr.push(Uint16Array.from(a.subarray(1),(x,i)=>Math.abs(x-a[i])));}
function scan(t){
 const {gs,metric}=model(t),ordinary=metric(0),un=[],opt=[],saved=[];let best=null;
 for(let a=0;a<rr[t].length;a++){
 let mask=0,s=0;gs.forEach(([r,i,j],f)=>{const x=rr[r-1][a+i+1]-rr[r-1][a+i];if(!x)mask|=1<<f;else if(x<0)s^=j;});
 const old=ordinary(s),now=metric(mask)(s);
 un[old]=(un[old]??0)+1;opt[now]=(opt[now]??0)+1;saved[old-now]=(saved[old-now]??0)+1;
 if(!best||old-now>best[0])best=[old-now,P[a],old,now,Array.from(rr[0].slice(a,a+t+1))];
 }
 return {un,opt,saved,best};
}
const tally=[2,3,4,5].map(scan);
const W=model(5);
function local(d,a){let mask=0,s=0;W.gs.forEach(([r,i,j],f)=>{const x=rr[d+r-1][a+i+1]-rr[d+r-1][a+i];if(!x)mask|=1<<f;else if(x<0)s^=j;});return W.metric(mask)(s);}
function pack(t){
 let lo=Infinity,hi=0,amin=0,amax=0,total=0,count=rr[t].length;
 for(let a=0;a<count;a++){
 let n=0;for(let d=0;d<=t-5;d+=5)for(let i=0;i<=t-d-5;i+=5)n+=local(d,a+i);
 if(n<lo){lo=n;amin=P[a];}if(n>hi){hi=n;amax=P[a];}total+=n;
 }
 return [lo,hi,amin,amax,count,total];
}
if(tally[4-1].opt.join()!=="65,940,7877,35267,62376,31342,11059"||
   tally[4-1].saved.join()!=="121476,24937,2466,47"||
   pack(30).join()!=="42,94,204793,1543951,148901,10319901")
  throw Error("tie-aware replay");
```
