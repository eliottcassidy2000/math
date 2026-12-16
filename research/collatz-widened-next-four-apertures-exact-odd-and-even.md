# Four more aperture plateaus at every integer distance

On the widened centered 30-wrap absolute incidence board, the exact read counts at four additional apertures are below. K is product phase in units of 1/242. Use the whole palette up to K; the formula persists until the next listed phase. The last row ends before 6048. At distance one all four need 10 reads by dimension, attained by singleton masks. For d≥2:

| K | Even d | Odd d |
| ---: | ---: | ---: |
| 4158 | 13d/2 | (13d+5)/2 |
| 4752 | 6d | 6d+1 |
| 5082 | 11d/2 | (11d+3)/2 |
| 5616 | ceil(31d/6) | ceil((31d+5)/6) |

Thus the first extra edge, at 4158, gives a **two-read surcharge on top of rounding** at odd distance; the single dual there does not see it. At 5082 two weighted cut ledgers, each separately too weak for some XOR totals, force the exact extra read *without enumerating banks*. These extend the [low-aperture integer frontier](https://github.com/eliottcassidy2000/math/blob/c22e719a91cdf739c07c668311b89d342c3986b0/research/collatz-widened-low-aperture-all-integer-distances-tree-cuts.md) and the [distance-8h fractionally sharp frontier](https://github.com/eliottcassidy2000/math/blob/eabf59e75495024e481849408f6536df19902b93/research/collatz-widened-exact-all-apertures-at-distance-8h.md). Multiplicities correspond to distinct actual products after the established widening lift. This is not a fixed-root stock claim.

## K=4158: a cut of two centers forces the second surplus read

There are only singleton masks and the pairs at phases 2016,2376,2772,3024,3168,3432,3872,4158. The pair {2,5} is independent of the remaining eight sites and costs ceil(3d/2). On the eight-site tree with the common outside root, the five independent sites are 0,1,6,7,9. Their degrees demand 5d edges. Suppose d=2k+1 and there are at most 5d+1 edges on this component. Then the sum of degree surpluses on these five sites plus the number of unmarked root spokes is at most one. The unmarked sites are 3,4,8.

For a chosen set of unmarked sites, minimize the cut by deciding the side of each independent site separately. An independent site of degree d can contribute at most k, and only if it neighbors the chosen set. Unmarked site 3 has neighbors 1,9, and site 8 has neighbors 0,9. Consequently both singleton-center cuts need help beyond the two degree-d neighbors. A single extra root spoke or a surplus at a site other than 9 cannot help both. The only remaining case is degree d+1 at 9 with no extra root spokes. To help both cuts, its edges to 3 and 8 must have multiplicity k+1 each, leaving no weight to the root. For the cut chosen by {3,8} it then contributes zero. The other contributing independent sites 0 and 1 give at most 2k total, again insufficient. Hence the eight-site component costs at least 5d+2, which yields the odd entry in the table. The explicit d=3 bank below plus any number of d=2 banks attains it.

## Three parity-ledger calculations

For any read bank write g for the XOR of all its masks. The cut at v has distance congruent to parity(g AND v) mod 2. A nonnegative cut ledger of integer weights W, per-cell capacity c and total weight S therefore requires, at odd d,

    cn ≥ S d + Σ_(v: parity(g AND v)=0) W_v.

There are only 1024 possible g. At 4752 the known capacity-two, weight-12 ledger has minimum parity charge two. At 5082 use the known capacity-two, weight-11 ledger **and** the new one in the replay, also capacity two with total weight 11. The maximum of their two parity charges is at least three for every g. Both bounds apply to every bank, including ones using slack masks or repetitions. At 5616 capacity six and weight 31 give minimum parity charge five. The replay checks these small identities directly over the full admitted palettes. For even d use the ordinary weighted lower bound.

The first three rows use the distance-two and distance-three seeds below. For 5616 use distances 2 through 7, adding copies of the distance-six bank of length 31. The lower expression increases by exactly 31 under d↦d+6, so no assumption about later integer feasibility is needed.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const map=new Map();
for(let i=0;i<Z.length;i++)for(let j=1;j<=30;j++){
 const [a,b]=Z[i], n=j*a*242/b;
 if(n>=31*242)continue;
 if(!map.has(n))map.set(n,[]);map.get(n).push([j,i]);
}
const phases=new Map();
for(const [n,row] of [...map].sort((a,b)=>a[0]-b[0])){
 let mask=0;for(const [j,i] of row.sort((a,b)=>b[0]-a[0])){
   mask|=1<<i;if(!phases.has(mask))phases.set(mask,[]);phases.get(mask).push(n);
 }
}
const rows=[[4158,2,[[1,2],[2,2],[4,1],[32,1],[36,1],[64,2],[128,2],[512,2]],[[1,4],[32,4],[64,8],[4,4],[128,4],[144,4],[520,4],[18,4],[768,4],[36,4],[257,4],[10,4]]],[4752,2,[[1,2],[2,1],[4,1],[32,1],[36,1],[64,1],[74,1],[128,2],[512,1],[520,1]],[[1,4],[32,4],[64,4],[4,4],[128,4],[144,4],[18,4],[768,4],[36,4],[257,4],[10,4],[584,4]]],[5082,2,[[1,1],[3,1],[4,1],[32,1],[36,1],[64,1],[72,1],[128,2],[512,1],[522,1]],[[1,4],[32,4],[128,4],[144,4],[80,4],[768,4],[36,4],[10,4],[260,4],[584,4],[3,4]]],[5616,6,[[1,4],[2,1],[4,3],[8,2],[16,1],[32,3],[36,1],[64,1],[72,1],[128,5],[144,1],[256,2],[512,2],[520,1],[522,1],[871,1],[879,1]],[[1,1],[8,1],[32,1],[64,1],[128,4],[512,1],[144,4],[520,2],[18,1],[36,4],[257,4],[10,1],[260,4],[72,2],[584,2],[3,3],[530,3],[96,3]]]], odd={"4158":[1,1,64,64,128,128,2,512,256,8,257,80,144,18,10,520,768,4,4,32,32,36],"4752":[1,1,2,10,18,32,32,36,36,72,80,128,144,144,257,260,520,584,768],"5082":[1,32,128,144,80,768,36,10,260,584,3,520,72,4,18,257,128,32]}, bank5616={"2":[2,3,10,36,96,128,144,257,260,530,584],"3":[1,3,10,36,36,72,80,96,128,144,144,257,260,260,530,584,768],"4":[3,3,8,32,36,36,72,80,96,128,144,144,144,257,257,260,260,520,530,530,584],"5":[1,3,3,4,8,10,36,36,36,72,80,96,96,128,128,144,144,144,257,257,260,260,530,530,584,584,768],"6":[3,3,3,8,10,32,36,36,36,72,80,96,96,128,128,128,144,144,144,257,257,257,260,260,260,512,520,530,530,584,584],"7":[1,3,3,3,4,8,10,32,36,36,36,72,72,80,96,96,96,128,128,128,144,144,144,144,257,257,257,260,260,260,520,530,530,530,584,584,768]};
const extra=[[1,1],[2,1],[4,1],[32,1],[36,1],[64,1],[72,1],[128,2],[512,1],[523,1]];
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const cost=(a,L)=>L.reduce((s,[v,w])=>s+w*p(v&a),0);
const wt=L=>L.reduce((s,[v,w])=>s+w,0);
const phase=a=>Math.min(...(phases.get(a)??[Infinity]));
const ar=Array.from({length:1024},(_,i)=>i);
function test(K,d,n,B){
 if(B.length!==n||B.some(a=>phase(a)>K)||ar.slice(1).some(v=>B.reduce((s,a)=>s+p(v&a),0)<d))throw Error("bank");
}
const parityLoss=(g,W)=>wt(W)-cost(g,W);
for(const [K,c,W,B] of rows){
 if([...phases.keys()].some(a=>phase(a)>0&&phase(a)<=K&&cost(a,W)>c))throw Error("capacity");
 if(K===5616){
   if(Math.min(...ar.map(g=>parityLoss(g,W)))!==5||wt(W)!==31)throw Error("31/6 parity");
   for(let d=2;d<=7;d++)test(K,d,Math.ceil((31*d+5*(d%2))/6),bank5616[d]);
 }else{
   test(K,2,wt(W),B.flatMap(([a,k])=>Array(k/4).fill(a)));
   test(K,3,({4158:22,4752:19,5082:18})[K],odd[K]);
   if(K===4752&&Math.min(...ar.map(g=>parityLoss(g,W)))!==2)throw Error("6d parity");
   if(K===5082){
    if(wt(W)!==11||wt(extra)!==11||
     [...phases.keys()].some(a=>phase(a)<=K&&cost(a,extra)>2)||
     ar.some(g=>Math.max(parityLoss(g,W),parityLoss(g,extra))<3))throw Error("paired duals");
   }
 }
}

```
