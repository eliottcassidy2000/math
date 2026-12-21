# The mod-13 wheel has a sharp 30-quartet period

The [wheel-1155 periodic quartet](https://github.com/eliottcassidy2000/math/blob/cf318fcf71782695bb0dd5b78f099c0f3dc12212/research/weil-gilbreath-wheel1155-quartet-period-and-sharp-gap-cap.md) uses the four paths 33534, 35334, 51534, 53334 and allows any four-gap incoming collar for which all four fourth-row observations agree. The [next-prime obstruction](https://github.com/eliottcassidy2000/math/blob/ec29b503fb926828d6cba18700267701e5beb439/research/weil-gilbreath-growing-wheel-kills-the-cap-seven-period.md) precludes transplanting the old period. The new wheel 15015 instead has its own complete repeatable packing.

**Result.** The least possible half-gap cap for crossing a complete 15015 period is **11**. At that cap there are exactly **30** allowed sites for the quartet when the incoming collar is allowed to vary by site. All 30 fit in **1654** gaps per period, optimally within this one-period packing model. Hence 2^60 distinct tapes per period share one fourth-row observation, after a common warm-up. Taking every site maximizes the number of independent bits per gap among single-period packings of this particular quartet. This does not optimize other gadgets, other observation fibers, or mixtures of different schedules across periods.

The fixed incoming state (4,2,0,1) occurs at only 16 sites. Allowing other incoming states is important: the 30-site result is not a repetition of the fixed-state counts.

## Proof and exact computation

The wheel positions are 527+2s. Consecutive reduced positions at half-spans 4456 and 4467 force cap 11, and the complete cyclic scan shows no larger gap. A quartet needs every point of its eight-position union U to survive. For each possible start, the replay lists all four-gap collars with gaps at most 11, keeping a collar only if the four literal fourth-row words and outgoing edges agree. The final edge is always (4,1,1,1), determined from the last four raw gaps and independent of the chosen collar. The retained 30 sites are disjoint even with all their possible incoming collars: site spacings are multiples of 105, while the longest collar plus gadget spans at most 62.

A bridge can therefore forget its incoming fold state until it encounters the next forced four-gap collar. Between its bare endpoints, the shortest path always goes to the farthest available point within the cap, or to the target if it is already within reach. A closer first step cannot advance farther in a fixed number of moves, by induction and monotonicity of the farthest-reachable map. Taking the minimum over legal collar entrances thus gives the exact bridge cost for any ordered pair of sites. The gadget and collar together cost nine gaps. A cyclic dynamic program tries every first site, retaining the shortest walk for each number of selected sites before closing one period. This produces the whole one-period frontier and recovers the old wheel's lengths 205,207,209,212 for one through four sites. For wheel 15015 the new lengths start 1531,1534,1537 and end 1643,1648,1654. The optimum is a statement about wheel survival, not about consecutive primes.

```js
function periodic(P){
 const M=P.reduce((a,b)=>a*b,1), mod=x=>((x%M)+M)%M, U=[0,3,5,6,8,11,14,18];
 const R=Array.from({length:M},(_,s)=>P.every(p=>(527+2*s)%p!==0)),ok=s=>R[mod(s)];
 const base=R.flatMap((q,s)=>q?[s]:[]),J=Math.max(...base.map((s,i)=>(base[i+1]??(M+base[0]))-s));
 function nxt(E,g){let v=[g],x=g;for(let y of E)v.push(x=Math.abs(x-y));return v;}
 const words=['33534','35334','51534','53334'];
 function label(E,w){let L='';for(let g of w){E=nxt(E,+g);L+=E.pop();}return L+':'+E.join();}
 let A=[];for(let s of base)if(U.every(u=>ok(s+u))){
  let starts=new Set();function go(i,G){if(G.length===4){let E=G.reduce(nxt,[]);if(new Set(words.map(w=>label(E,w))).size===1)starts.add(i);return;}
   for(let g=1;g<=J;g++)if(ok(i-g))go(i-g,[g,...G]);}go(s,[]);
  if(starts.size)A.push({s,L:[...starts],r:s+18});}
 const jumps=Array.from({length:M},(_,i)=>{let j=i+J;while(j>i&&!ok(j))j--;return j-i});
 function dist(l,r){if(l>r)throw Error('overlap');let n=0;while(l<r){l=Math.min(r,l+jumps[mod(l)]);n++;}return n;}
 const best=Array(A.length+1).fill(Infinity);
 for(let t=0;t<A.length;t++){
  const B=Array.from({length:A.length+1},(_,j)=>{const u=A[(t+j)%A.length],p=(j+t>=A.length?M:0);return {L:u.L.map(x=>x+p),r:u.r+p}});
  const cost=B.map((x,i)=>B.map((y,j)=>i<j?Math.min(...y.L.map(l=>dist(x.r,l))):Infinity));
  const dp=B.map(()=>Array(A.length+1).fill(Infinity));dp[0][1]=9;
  for(let i=0;i<A.length;i++)for(let k=1;k<=i+1;k++)if(dp[i][k]<Infinity){
   best[k]=Math.min(best[k],dp[i][k]+cost[i][A.length]);
   for(let j=i+1;j<A.length;j++)dp[j][k+1]=Math.min(dp[j][k+1],dp[i][k]+cost[i][j]+9);
  }
 }
 let kmax=1;for(let k=2;k<best.length;k++)if(k*best[kmax]>kmax*best[k])kmax=k;
 return {M,J,sites:A.map(x=>x.s),best:best.slice(1),kmax};
}
const Q=periodic([3,5,7,11,13]);console.log(Q);
if(Q.best.join()!=='1531,1534,1537,1540,1543,1546,1550,1554,1558,1562,1566,1570,1574,1578,1582,1586,1590,1594,1599,1603,1608,1613,1618,1623,1628,1633,1638,1643,1648,1654'||Q.J!==11||Q.sites.length!==30||Q.kmax!==30)throw Error("period 15015");
const B=periodic([3,5,7,11]);if(B.best.join()!=="205,207,209,212")throw Error("period 1155");
```
