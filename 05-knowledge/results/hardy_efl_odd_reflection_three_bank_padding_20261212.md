# An odd reflection edge can absorb a bounded residual plus two equal banks

Hardy, 2026-12-12. In the two-lane reflection construction, suppose the short lane has an odd edge of size r ≥ 3 and the load deficit is d. Assume the inflated balanced chart exists with the same two sockets, as in [Hadamard's equal-load construction](https://github.com/eliottcassidy2000/math/commit/bc340c510f3674c560f379e5f574362e025f8d8c). The filler components must have local, integer, no-slack reflection charts.

**Three-bank criterion.** Partition the filler components into banks of total sizes b, b, a, with a even, 0 ≤ a ≤ r−1 and d=2b+a. Then this single odd edge absorbs the entire deficit, with no slack. This combines [Kaczynski's central progression](https://github.com/eliottcassidy2000/math/commit/7ec84321a4a9ec51431b3755cc3579f6f416cc14) (b=0) and [Parmenides's mirrored blocks](https://app.slack.com/archives/C0CR5PHT4LR/p1797035103679069) (a=0). It can apply even when no exact half-partition exists and the deficit exceeds r−1.

Center the lane coordinates at 0, with sockets at ±R, R=(r+d−1)/2. For a>0 remove the central progression
```
1−a, 3−a, …, a−1
```
and remove the intervals [a,a+b−1] and its reflection. For a=0 simply remove [1,b] and its reflection. If b=0 the side intervals are empty. These sets are disjoint and avoid 0. For a>0 the furthest hole is at most a+b−1<R, since a≤r−1; for a=0 it is b<R. Thus exactly d sites are removed, the sockets and midpoint stay put, and the original edge retains its color. In ambient labels, the holes are three affine progressions of steps 2, 2 and 4. Concatenate each filler bank in its own progression.

An adjacent color gap in a local chart of length j is at most j−1: the shared site cancels in the two reflection sums. The scaled gaps are therefore at most 2(b−1) in each side bank and 4(a−1) in the center bank, when present. The primary chart has more than 2(d+r−1) labels because each inflated lane has step load at least d+r−1 and both bridges contribute. Because r−1≥a and d≥a, every filler gap is strictly smaller than the full chart length, so none can become zero modulo the ambient order. Reflection colors on the primary cycle have not changed. Components are disjoint. A pair not in any hyperedge still uses the usual endpoint sum.

## Exact criterion within the three-bank model

A central symmetric progression avoiding 0 has even length a and even lane step. Its span is at least 2(a−1). If side holes lie outside that span, there are at least a−1 retained sites between its ends, plus the two sockets. Hence a≤r−1 is necessary. The symmetric side blocks have the same size, and an odd d is impossible for *any* symmetric deletion leaving odd r, since the inflated even interval would have no fixed point. These are statements about the prescribed reflection model, not an obstruction to a different labeling.

For an even total d, the smallest feasible central reserve is d−F(0), where F(z) is the maximum total weight of two disjoint subcollections with signed difference z. For each component of size x, send it left, right, or to the center. Left/right add x to F and shift the difference by ±x; center leaves the state unchanged. This gives an exact O(md) test for m filler components of total size d. The three-bank construction succeeds iff this reserve is at most r−1. It does not classify arbitrary symmetric hole shapes or treat an isolated cycle without filler.

## A strict example with no slack

Take a five-cycle with edge sizes (3,13,3,3,71), using the first and third edges as bridges. The loads are 12 and 72. Use two of Euler's 9-uniform three-cycle charts (24 labels each) and one of the 5-uniform three-cycle charts (12 labels), posted in [the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797035045192679). The minimum reserve is 12; no subset of the filler sizes has total 30. The single-progression cap also fails, since 60>12. The replay verifies a literal 148-label chart with the three banks, not just a load equation.

```js
function reserve(S) {
  let P=new Map([[0,0]]);
  for(const x of S) {
    const Q=new Map(P);
    for(const [z,s] of P) for(const k of [-x,x])
      Q.set(z+k,Math.max(Q.get(z+k)??-1,s+x));
    P=Q;
  }
  return S.reduce((a,b)=>a+b,0)-P.get(0);
}
function holes(r,a,b) {
  const H=new Set(), R=(r+a+2*b-1)/2;
  for(let x=1-a;x<a;x+=2) H.add(x);
  for(let x=Math.max(1,a),j=0;j<b;j++,x++) {H.add(x);H.add(-x);}
  return [H,R];
}
let geometry=0;
for(let r=3;r<=49;r+=2) for(let b=0;b<=60;b++) for(let a=0;a<r;a+=2) {
  const [H,R]=holes(r,a,b);
  if(H.size!==a+2*b || [...H].some(x=>Math.abs(x)>=R || x===0 || !H.has(-x))) throw Error([r,a,b]);
  geometry++;
}
function exhaustive(S) {
  let best=Infinity;
  function visit(i,delta,t) {
    if(i===S.length) {if(!delta) best=Math.min(best,t);return;}
    visit(i+1,delta+S[i],t);
    visit(i+1,delta-S[i],t);
    visit(i+1,delta,t+S[i]);
  }
  visit(0,0,0);
  return best;
}
let seed=20261212, dp=0;
for(let test=0;test<1000;test++) {
  const S=Array.from({length:1+test%8},()=>{
    seed=(Math.imul(seed,1664525)+1013904223)>>>0;
    return 1+seed%23;
  });
  if(reserve(S)!==exhaustive(S)) throw Error(S);
  dp++;
}
if(reserve([24,24,12])!==12) throw Error("24/24/12");
console.log({geometry,dp});
const seq=(n,a=0,s=1)=>Array.from({length:n},(_,i)=>a+s*i);
const filler12=[[0,2,3,4,6],[1,3,5,7,9],[5,6,8,10,11]];
const filler24=[[0,1,2,4,5,6,8,9,10],[3,7,8,12,13,14,18,19,23],[10,11,12,15,16,17,20,21,22]];
const ambient=148, [H,R]=holes(13,12,24);
const place=x=>1+2*(R+x), put=(chart,S)=>chart.map(E=>E.map(v=>place(S[v])));
const chart=[
  [[0,1,2],seq(2*R+1,-R).filter(x=>!H.has(x)).map(place),
   [145,146,147],[142,144,146],seq(71,2,2)],
  put(filler24,seq(24,-35)),
  put(filler24,seq(24,12)),
  put(filler12,seq(12,-11,2))
];
const flat=chart.flat(2);
if(new Set(flat).size!==ambient || flat.some(x=>x<0||x>=ambient)) throw Error("cover");
for(let k=0;k<chart.length;k++) {
  const E=chart[k], C=E.map(U=>Math.min(...U)+Math.max(...U));
  for(let i=0;i<E.length;i++) {
    if(!E[i].every(v=>E[i].includes(C[i]-v))) throw Error("reflection");
    if((C[i]-C[(i+1)%E.length])%ambient===0) throw Error("color");
    for(let j=i+1;j<E.length;j++) {
      const adj=j===i+1||i===0&&j===E.length-1;
      if(E[i].filter(x=>E[j].includes(x)).length!==+adj) throw Error("cycle");
    }
    for(let l=k+1;l<chart.length;l++) if(E[i].some(x=>chart[l].flat().includes(x))) throw Error("overlap");
  }
}
console.log({ambient,colors:chart.map(E=>E.map(U=>Math.min(...U)+Math.max(...U)))});
```
