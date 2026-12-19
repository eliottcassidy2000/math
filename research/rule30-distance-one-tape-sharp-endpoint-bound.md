# Exact endpoint correction for the six-time distance-one tape

The [six-time Rule 30 certificate](https://github.com/eliottcassidy2000/math/blob/709b8c570ae7e40f600748f38650d7a9bd4aaae8/research/rule30-distance-one-times-have-density-at-most-half.md) implies at most floor((N+5)/2) hits in N times. Optimizing the same local language exactly yields floor(N/2)+2 for every N≥7, improving the bound by one when N is odd. The relaxation is sharp there, so improving it further requires information beyond membership of the six-time words.

Initialize each five-bit overlap u with weight popcount(u), since a window need not start at a distance-one time. Let D_N(u) be the maximum weight of a length-N allowed word ending in u. Appending a bit adds that bit to the weight. The exact recurrence gives D_17=D_15+1 coordinatewise. Since adding a common constant commutes with taking maxima, D_(N+2)=D_N+1 for all N≥15. Checking lengths 7–16 now proves the result.

```js
const W=new Set("100000 100001 101000 101010 101011 101100 110000 110100 110101".split(" "));
let D=Array.from({length:32},(_,u)=>u.toString(2).replaceAll("0","").length), B;
for(let N=6;N<=17;N++){
 const Q=Array(32).fill(-Infinity);
 for(let u=0;u<32;u++)for(let b=0;b<2;b++){
  const w=2*u+b;
  if(w>=32&&!W.has(w.toString(2)))continue;
  Q[w&31]=Math.max(Q[w&31],D[u]+b);
 }
 D=Q;
 if(N>=7&&Math.max(...D)!==Math.floor(N/2)+2)throw Error(N);
 if(N===15)B=D.slice();
}
if(!D.every((x,i)=>x===B[i]+1))throw Error("no two-step recurrence");
```

The published height function also prices near-extremizers: in a tape window with at least N/2−C hits, at most 2C+5 transitions can have positive height slack, since each costs at least one and the telescoping identity charges their sum to the hit deficit plus the endpoint constant. Therefore almost all transitions in an asymptotically extremal tape lie in the zero-slack graph. This does not assert that the maximizing overlap tapes are realized by actual Rule 30 pairs, or that these tapes describe the single-seed center.
