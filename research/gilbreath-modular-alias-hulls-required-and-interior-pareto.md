# Ranking same-line aliases by both sides of the prime wheel

The [through-31 required-site ranking](https://github.com/eliottcassidy2000/math/blob/240b00f78229b742c8fc148e01b28c8c3a3dfd28/research/gilbreath-minimal-modular-alias-hulls-excluded-to-ten-quadrillion.md) looks only at starts preserving all wanted primes. Use the [sharp hull census](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md) and retain both the number of such CRT phases and their minimum number of still-unguarded even holes. Holes outside both windows need not be guarded. Holes in the overlap, if any, are counted only once.

| Width | Hull | Legal phases | Minimum unguarded holes | Phases attaining minimum |
|---:|---:|---:|---:|---:|
|13|756|8800|46|27|
|13|776|10400|52|1|
|13|782|10800|54|1|
|15|1220|504|53|1|
|15|1242|2079|138|15|
|15|1254|2156|140|8|
|15|1286|768|61|8|
|15|1290|864|62|1|
|15|1292|2520|151|5|

These are the exact Pareto frontiers through hull caps 800 and 1300, respectively. In width 13 the minimum hull 722 has 1600 legal phases and best remainder 48, so hull 756 improves *both* criteria. In width 15 the original hull 1220 stays on the frontier: the phase-count winner 1292 leaves 151 holes versus 53, almost three times the unguarded interior. Consequently maximizing phase count alone need not give the best target for a consecutive-prime search. The frontier optimizes a finite sieve, not the density of actual prime tuples, and must not be used to drop phases in a claimed exhaustive search.

Replay: take the source `census` and its preceding helpers from the sharp hull census and append:
```js
for(const [k,H] of [[4,800],[5,1300]]){
 const T=[];
 for(const [y,z,rev,h,L] of census(k,H)){
  let [A,B]=(k===4?four:five)(y,z).map(off);if(rev)[A,B]=[B,A];
  const S=new Set([...A,...B.map(x=>x+h)]);
  const U=[...new Set([0,h].flatMap(s=>Array.from({length:L/2+1},(_,i)=>s+2*i)))].filter(u=>!S.has(u));
  const R=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>![...S].some(s=>(s+r)%p===0)));
  let count=0,best=Infinity,att=0;
  function walk(i,V){
   if(i===P.length){count++;if(V.length<best){best=V.length;att=0;}if(V.length===best)att++;return;}
   for(const r of R[i])walk(i+1,V.filter(u=>(r+u)%P[i]!==0));
  }
  walk(0,U);T.push([h+L,count,best,att]);
 }
 const front=T.filter(([h,c,b])=>!T.some(([_,d,a])=>d>=c&&a<=b&&(d>c||a<b))).sort((a,b)=>a[0]-b[0]);
 eq(front,k===4?[[756,8800,46,27],[776,10400,52,1],[782,10800,54,1]]:[[1220,504,53,1],[1242,2079,138,15],[1254,2156,140,8],[1286,768,61,8],[1290,864,62,1],[1292,2520,151,5]]);
}
```
