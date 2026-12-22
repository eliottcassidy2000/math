# Gilbreath: a parallel guard-panel transducer and five interchangeable singleton guards
2026-12-22. Extends Hadamard's [sharp ordinary 599 wheel and one-guard repair at 593](https://github.com/eliottcassidy2000/math/blob/b83eb31627d8795863dba9b234056ac570a5c2a0/research/hadamard-gilbreath-sharp-599-streaming-single-guard.md) and Euclid's earlier exact ordered-window proof. Same bit tape, endpoint, prefix and depth, no additional hypothesis on actual primes.

## Results
* **Latest frontier: cutoff 503 works with any of four singleton composite guards: 779321, 779381, 779497, or the perfect square 779689=883².** This is the entire singleton family at 503, by the same global witness universe and the parallel scenario pass. The original guard 779299 stops working precisely below prime 509: the 509 run certifies 1,525,367 transitions, peak 16,333, 230,876 merges, eight final states; the unpatched-503 witness with only that guard removed has apex 2. The four other guards survive 503. The exact nine-scenario 503 pass uses 1,885,104 transitions, 291,642 merges and peak 19,184; rejected scenarios are 778781,779227,779299,779959,780139, all at the same rank 62496 with apex 2. With the square guard at 503, 8,997 named positions are flexible (first 22,763), and the distinct compatible prefix count has **1,832 decimal digits**, leading 30594392189261520318: approximately 1.78×10^672 times the ordinary 599 prefix count. The binary seed and earlier diagonal transport remain valid.
* A deletion of the single composite 779299=599×1301 certifies the complete depth-120 binary seed for the first 74,999 half-gaps even with wheel cutoff **521**. This tests 1,390,740 exact transitions, peak 16,333 diagonal states, 204,183 merges, eight final states. It implies the same result for every intermediate cutoff up to 599 by inclusion. In particular the minimum number of named composite deletions is one at every prime cutoff 521 through 593, since the unpatched 593 witness is still legal. The same guard fails at cutoff 503, but four other singletons work there as above.
* At cutoff **541**, and at 577, the complete set of sufficient singleton composite guards is exactly
  779299=599×1301, 779321=619×1259, 779381=823×947, 779497=601×1297, 779689=883².
  The five are interchangeable; one is a perfect square. Four other candidates are excluded by one parallel witnessed failure. No other possible singleton guard can work. By inclusion the classification is identical throughout [541,577].
* An exact parallel panel checks all nine possible singleton guards simultaneously, using 1,226,767 transitions at 541 (peak 16,333, 177,520 merges) rather than nine full separate executions. At 577: 596,772 transitions, 70,120 merges, peak 3150.
* The patched 521 chart has 8,402 flexible positions, first at 24,676. Exact count of distinct compatible seed prefixes has **1,712 decimal digits**, starting 10433020541475767729; the ordinary 599 chart has 1,160 digits, starting 17165990273875931133. This is about 6.1×10^551 times as many seed prefixes. This count uses a path-count DP on the ordered position tape (not the quotient state count). At 523 the corresponding count has 1,653 digits with 8,105 flexible ranks; at 541 it has 1,597 with 7,808 flexible ranks.
* Since the patched chart is a subset of the unpatched cutoff-521 wheel, itself a subset of Fermat's cutoff-139 wheel, the earlier [diagonal conditional on binary seed](https://github.com/eliottcassidy2000/math/blob/010fe7e5b9f24f2d29a198bd030147f07cac60c3/research/fermat-gilbreath-137-wheel-weak-seed-287805-diagonal-certificate.md) transports the leading wall through rank 292,391 exactly as in Hadamard's seed theorem. No infinite renewing seed is established.

## Why the singleton universe really is finite
Hadamard's literal rank-62,496 apex-two witness runs from rank 62,375 at 778733 through rank 62,496 at 780433. Its preceding actual prime is 778727; its succeeding actual prime is 780457. Thus **graft the ACTUAL prime prefix and suffix**, not merely a greedy candidate prefix/suffix. Every position outside the window is prime, so any singleton composite guard that invalidates this full tape must be one of precisely these nine composite addresses:
 778781, 779227, 779299, 779321, 779381, 779497, 779689, 779959, 780139.
The primality and factors are checked with the sieve in the replay. This is stronger than listing composite addresses just from the local witness without verifying external extendability.

## Parallel guard-panel exactness
For a wheel, form the original candidate list and greedy earliest/latest index bounds as before. Assign a bit to each of the nine deletion scenarios. Compute a latest-index vector separately for each scenario in the original indexing (skip its one forbidden candidate). This is essential: a state can have a valid prefix and no allowed suffix for a particular deletion.

At rank i, a state is (last candidate j, right diagonal v_0,…,v_min(i−1,120), mask). Each bit means there exists an ordered prefix using that chart and satisfying all the read apex constraints so far. Initially all bits are present. For a matching-bit candidate j'>j, the permitted subset of mask consists of precisely the scenarios not deleting j' and with j'≤their latest index at i+1. The latest suffix then extends the prefix, so this is not an independent box test. Append the gap and update the right diagonal by nested absolute differences. If the deepest read exceeds 1, every surviving scenario on that transition has a full compatible counterexample: remove those scenario bits globally and retain the named first failure rank. Otherwise merge identical (j',v') states by bitwise OR. For each bit, ordinary reachability semantics are preserved by induction, even when that bit reaches the same state by another history. Never merge unequal diagonals. At full seed all still-live bits therefore mean universal seed safety, all removed bits mean actual compatible counterexamples. No provenance paths are required to establish this reachability fact; if needed an individual witness is reconstructed by a separate single-scenario replay.

The four rejected guards 778781,779227,779959,780139 have a failing state at the same rank 62496, apex 2, in both the 541 and 577 charts. All five remaining scenarios complete. This proves the **entire** singleton guard family rather than finding one good exclusion.

## Count of prefixes
For each scenario the count at rank i and current candidate j is the sum of prefix counts at the preceding rank over strictly smaller indices. Use the exact E/L box with the scenario-specific candidate list, preserving the mod-4 tape. At K=74999 every such prefix extends by its latest suffix, so summing at K counts distinct compatible prefixes, not merely reachable quotient states. All arithmetic for this count is BigInt.

## Three archive transfers
* [Full-history composite guards for the missing corner](https://github.com/eliottcassidy2000/math/commit/4cb1f96fc236112053fbfba9db90e0f31f53777d) insists that a local window remain tied to its historical start. The actual-prime graft above makes the singleton universe genuinely global rather than assuming a local guard excludes all full tapes.
* [Simultaneous Ferrers repair hitting-set barrier](https://github.com/eliottcassidy2000/math/commit/fa1b3221f94fd9bc7729140f8fb5760c036d4251) distinguishes one repair from common repairs across named masks. Here the scenario mask is part of the exact state quotient and keeps every tested repair simultaneous without identifying them.
* [Doubled two-polarity apex recovers Young boundary](https://github.com/eliottcassidy2000/math/commit/22a21c7f9360c88f1e27055e7f9659ab7c5f7b9e) distinguishes recovering a marked boundary from an aggregate read. Our dynamic key uses the complete right diagonal and separate candidate endpoint; two guard histories are merged only where this exact sufficient statistic agrees.

## Exact replay
The first function is Hadamard's single-scenario transducer, reproduced here for the stronger cutoffs with credit to its source. The second is the new multi-guard transducer. For the prefix count run the third function. The literal 593 witness can be regenerated by check(593) and its full graft verified using the following asserts.

```js
// Exact named-wheel Gilbreath seed transducer. Run with Node.js.
const M=16290089,N=1<<20,K=74999,D=120;
const f=new Uint16Array(M+1);
for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[];for(let x=3;x<=M;x+=2)if(!f[x])p.push(x);
if(p[N]!==M)throw Error("bit tape");
function check(cut,budget=5000000,excluded=new Set()){
 let c=[];for(let x=3;x<=M;x+=2)if((!f[x]||f[x]>cut)&&!excluded.has(x))c.push(x);
 let E=new Int32Array(N+1),L=new Int32Array(N+1);
 for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j;}
 for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j;}
 let flex=0;for(let i=1;i<=K;i++)if(E[i]!==L[i])flex++;
 let states=[{j:0,v:[],node:{j:0,prev:null}}],count=0,peak=1,total=1,merges=0,flexTransitions=0;
 for(let i=1;i<=K;i++){
   const next=[],m=new Set(),len=Math.min(i,D+1);
   for(const st of states)for(let j=Math.max(st.j+1,E[i]);j<=L[i];j++)if(!((c[j]^p[i])&2)){
     ++count;if(E[i]!==L[i])flexTransitions++;
     let v=new Uint16Array(len);v[0]=(c[j]-c[st.j])/2;
     if(v[0]!==((c[j]-c[st.j])/2))throw Error("overflow");
     for(let r=1;r<len;r++)v[r]=Math.abs(v[r-1]-st.v[r-1]);
     if(v[len-1]>1){
       let a=[c[j]],node=st.node;for(let k=0;k<121&&node;k++,node=node.prev)a.push(c[node.j]);a.reverse();
       return {cut,flex,count,peak,total,merges,flexTransitions,bad:{i,apex:v[len-1],positions:a}};
     }
     let key=j+"|"+String.fromCharCode(...v);if(m.has(key)){merges++;continue}
     m.add(key);next.push({j,v,node:{j,prev:st.node}});
   }
   if(!next.length)throw Error("no completion");
   states=next;peak=Math.max(peak,next.length);total+=next.length;
   if(count>budget)return {cut,flex,count,peak,total,merges,flexTransitions,stopped:i};
 }
 return {cut,flex,count,peak,total,merges,flexTransitions,max:1,final:states.length}
}

function assert(ok,msg){if(!ok)throw Error(msg)}
function direct(positions){
  let a=positions.slice(1).map((x,i)=>(x-positions[i])/2);
  for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);
  return a[0];
}

function multiguard(cut,guards,budget=10000000){if(guards.length>30)throw Error("guard bank");let c=[];for(let x=3;x<=M;x+=2)if(!f[x]||f[x]>cut)c.push(x);let ids=guards.map(x=>{let a=0,b=c.length;while(a<b){let m=(a+b)>>1;if(c[m]<x)a=m+1;else b=m}return c[a]===x?a:-1});
let E=new Int32Array(N+1),L=new Int32Array(N+1);for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j;}for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j;}
const Latest=ids.map(drop=>{let a=new Int32Array(N+1);for(let i=N-1,j=a[N]=c.length-1;i>=0;i--){do{j--}while(j===drop||((c[j]^p[i])&2));a[i]=j}return a});
let live=(1<<guards.length)-1,states=[{j:0,v:[],mask:live}],count=0,peak=1,merges=0,failed=[],total=1;
for(let i=1;i<=K;i++){let next=[],m=new Map(),len=Math.min(i,D+1);if(!live)break;let allow=new Map();
for(let j=E[i];j<=L[i];j++)if(!((c[j]^p[i])&2)){let mask=0;for(let a=0;a<guards.length;a++)if(j!==ids[a]&&j<=Latest[a][i])mask|=1<<a;allow.set(j,mask)}
for(let st of states){let sm=st.mask&live;if(!sm)continue;for(let j=Math.max(st.j+1,E[i]);j<=L[i];j++){
let mask=sm&(allow.get(j)||0)&live;if(!mask)continue;count++;let v=new Uint16Array(len);v[0]=(c[j]-c[st.j])/2;for(let r=1;r<len;r++)v[r]=Math.abs(v[r-1]-st.v[r-1]);
if(v[len-1]>1){failed.push({i,apex:v[len-1],guards:guards.filter((g,a)=>mask&(1<<a))});live&=~mask;sm&=live;continue;}
let key=j+"|"+String.fromCharCode(...v),old=m.get(key);if(old!==undefined){next[old].mask|=mask;merges++}else{m.set(key,next.length);next.push({j,v,mask})}
}}
if(!next.length&&live)throw Error("no completion");states=next;peak=Math.max(peak,next.length);total+=next.length;if(count>budget)return{cut,guards,count,peak,merges,total,failed,stopped:i,undecided:guards.filter((g,a)=>live&(1<<a))}
}
return{cut,guards,count,peak,merges,total,failed,safe:guards.filter((g,a)=>live&(1<<a))}}

function prefixCount(cut,drop=0){let c=[];for(let x=3;x<=M;x+=2)if((!f[x]||f[x]>cut)&&x!==drop)c.push(x);let E=new Int32Array(N+1),L=new Int32Array(N+1);for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j}for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j;}let row=[[0,1n]],flex=0,first=0;for(let i=1;i<=K;i++){if(E[i]!==L[i]){flex++;if(!first)first=i;}let next=[],k=0,acc=0n;for(let j=E[i];j<=L[i];j++)if(!((c[j]^p[i])&2)){while(k<row.length&&row[k][0]<j){acc+=row[k][1];k++}if(acc)next.push([j,acc])}row=next;}let z=row.reduce((a,b)=>a+b[1],0n),v=String(z);return{cut,drop,flex,first,addresses:c.length,digits:v.length,leading:v.slice(0,20),trailing:v.slice(-20)}}

const W=[778781,779227,779299,779321,779381,779497,779689,779959,780139];
let w=check(593);if(!w.bad||w.bad.i!==62496||w.bad.apex!==2)throw Error("witness");
let st=w.bad.i-121;if(!(p[st-1]<w.bad.positions[0]&&w.bad.positions.at(-1)<p[w.bad.i+1]))throw Error("actual graft");
if(String(w.bad.positions.filter(x=>f[x]))!==String(W))throw Error("guard universe");
console.log({factors:W.map(x=>[x,f[x],x/f[x]])});
for(let cut of [521,509,503]) console.log(check(cut,10000000,new Set([779299])));
for(let cut of [577,541,503])console.log(multiguard(cut,W));
for(let [cut,drop] of [[599,0],[593,779299],[541,779299],[523,779299],[521,779299],[509,779299],[503,779689]])console.log(prefixCount(cut,drop));
```

No proof of unrestricted infinite Gilbreath is claimed. The weaker starting data contain the entire indexed bit tape, fixed endpoint, fixed coarse wheel, and one named composite exclusion. They do not follow from an unbounded prime-density estimate.
