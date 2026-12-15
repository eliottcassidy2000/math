# A necessary profile screen at the first remaining degree-57 budget

Assume the hypothetical degree-57 diameter-two Moore graph exists. The [51-pin exclusion](https://github.com/eliottcassidy2000/math/blob/88975d68d109d5ec117169afe0d4ded6ec16ba9e/research/moore-57-52-pin-overlap-second-moment.md) leaves 52 as the first remaining imposed budget. Extending its second-moment test to mixed moves gives this necessary screen:

| Moved | Unchanged | Survivors | Largest repeated block | Passing triples |
|---:|---:|---:|---:|---:|
|50|2|691–779|6–10|272|
|51|1|642–777|6–12|534|
|52|0|593–774|5–13|863|

In particular, three unchanged pins cannot occur in a 52-pin repair. These are envelopes: not every integer inside an interval need pass, and a passing numerical triple is not a graph configuration or repair. The [named-block parity obstruction](https://github.com/eliottcassidy2000/math/blob/44546234eaa0f5f29dd5f9d121a61738540f7499/research/weil-moore-marked-block-parity-hole-in-first-pin-budget.md) is a separate filter on the survivor triples: individual partitions can fail even when the moments pass.

## Mixed second moment

Write k for movers, s=52−k, r for surviving sites, E for the sum of survivor degrees, δ=5, and D=r−3250+58k+s for repeated deletion charges. An optimal 52-pin repair cannot contain a redundant unchanged pin, by the 51 lower bound, so this expression for D is exact. The all-unchanged case cannot get to the known 913-site cap, nor can k=1.

Each survivor x has degree at least δ plus the sum of all t_w−1 repeated charges at its deleted neighbors w. There is now only an inequality, since some unchanged pins may not touch x. Every w has at least δ surviving neighbors. Thus sum(deg(x)−δ)^2 ≥ δ(k(k−1)−D). This uses nonnegative marks and the exact pair count on movers. The first-moment version gives E≥(57−k)r−57s+δD. The [zero-cut spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/9c1dfd564ee17cddeabc2bf5165985a053b11bc0/abstract-concepts/moore-independent-mover-schur-complement.md) adds E≥8r²/(400−k)−8r.

For threshold j use P_j(x)=(x−j)(x−j−1). Subtract the [uniform endpoint edge certificate](https://github.com/eliottcassidy2000/math/blob/a97cd349e9ea36495dbeb9ca3b71642ff90972a0/research/moore-pentagon-occupancy-uniform-degree-certificate.md). The minimum exact edge-slack ratio to P_j(d)/d+P_j(e)/e on the admissible degree box gives a nonnegative coefficient for sum P_j. In that sum substitute the mixed moment above after expanding around δ. The admissible maximum degree of a survivor is floor((r−1)/17): each neighbor already gives one immediate endpoint and at least (δ−1)^2 distinct three-step endpoints. Applying the three-path, pentagon, and rooted matching tests leaves the displayed profiles.

The final tests on t are the two standard pair-design overlap lower bounds; the cap from two branches retaining at least 56−2(k−t)−s matching pairs; and the requirement that δ+t−1 fit at a survivor adjacent to a maximum-overlap vertex. The replay outputs [count, min r, max r, min t, max t] by mover count. All cutoff comparisons for the endpoint and three-path tests are cleared to integers.

```js
console.log((()=>{
const n=3250,B=52,delta=57-B,cache=new Map,rows=[];
function coeff(j,cap){let key=100*j+cap;if(cache.has(key))return cache.get(key);let p=0,q=1,seen=false,S=3*j*j-j,I=-2*j**3-j*j+j;
 for(let x=delta;x<=cap;x++)for(let y=x;y<=cap;y++){const t=(x-j)*(x-j-1)*y+(y-j)*(y-j-1)*x;if(!t)continue;const c=2*(x-1)*(y-1)+(x<=j&&y>j?y-x:0),v=(c-2*S)*x*y-I*(x+y);if(!seen||v*q<p*t){p=v;q=t;seen=true;}}
 let a=[S,I,p,q];cache.set(key,a);return a;
}
for(let k=2;k<=B;k++)for(let r=1;r<=913;r++){
 const s=B-k,D=r-n+58*k+s,cap=Math.floor((r-1)/17);if(D<k-1||cap<delta)continue;
 const h=400-k,L=Math.max(delta*r,(57-k)*r-57*s+delta*D,Math.ceil((8*r*r-8*r*h)/h));
 for(let E=L+(L%2);E<=cap*r;E+=2){
  if(BigInt(E)*(BigInt(E-r)**2n+BigInt(r*r))>BigInt(r-1)*BigInt(r)**3n)break;
  let ok=true;
  for(let j=delta;j<=Math.floor(E/r)+1;j++){let [S,I,p,q]=coeff(j,cap),l=j-delta;
   const penalty=Math.max(0,delta*(k*(k-1)-D)-(2*l+1)*(E-delta*r)+l*(l+1)*r);
   if(BigInt((S+1)*E+(I+1)*r-r*r)*BigInt(q)+BigInt(p)*BigInt(penalty)>0n){ok=false;break;}}
  if(!ok)continue;
  for(let t=2;t<=k;t++){
   if(t*(k-t)+t-1>D||t*D<k*(k-1)||56-2*(k-t)-s>=2)continue;
   // A maximum-overlap site returns at least t−1 to at least δ survivors.
   if(delta+t-1>cap)continue;
   rows.push([k,r,t]);}
  break;
 }
}
return Object.fromEntries([...new Set(rows.map(x=>x[0]))].map(k=>{let a=rows.filter(x=>x[0]===k);return [k,[a.length,Math.min(...a.map(x=>x[1])),Math.max(...a.map(x=>x[1])),Math.min(...a.map(x=>x[2])),Math.max(...a.map(x=>x[2]))]]}));
})());
```
