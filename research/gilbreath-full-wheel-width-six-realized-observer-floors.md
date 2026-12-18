# Full-wheel width-six observers: exact cap floors and genuine prime representatives

Starting from [Euler's positive and mod-3 observer](https://github.com/eliottcassidy2000/math/blob/e53e8e376cc7b96e7ea62d7c767d04968c56c6a3/research/gilbreath-width-six-mod3-admissible-probe-cap.md), impose all prime-site wheels on the six positive old half-gaps in {1,2,3}. With seven sites only p≤7 can obstruct admissibility. The mod-2 wheel is automatic on the odd prime sites. For p=3,5,7 the cumulative half-gap sites (including zero) must miss a residue; multiplication of sites by 2 does not change this test. Counts after these filters are **127 → 52 → 48**. No filter is placed on the synthetic probes.

## Exact table

Each entry gives (fixed, causal, public full-right) minimum alternating cap, starting odd. At horizon 12, the causal observer is genuinely allowed to use the first non-old right output for its last relevant probe; it is not restricted to the old right prefix.

| Wheels kept | old words | horizon 10 | horizon 11 | horizon 12 |
|---|---:|---|---|---|
| 3 | 127 | (9,9,8) | (8,8,8) | (8,7,7) |
| 3,5 | 52 | (7,7,6) | (6,6,6) | (6,5,5) |
| 3,5,7 | 48 | (7,7,6) | (6,6,6) | (6,5,5) |

In particular the 7-wheel deletes four words but changes none of these nine prices beyond the 5-wheel. For the full-wheel bank, the first fixed drive at horizon 11 is (3,6,3,2,1,6). The standard finite worst-case search keeps all strips consistent with the observations; choices can split only after the corresponding far-end value has arrived. Check each displayed cap and the immediate predecessor. In public-right mode the boundary is known before any choices; both public and causal observers may then use each new output when it arrives. At deadline 12 this means the last choice may use the first non-old output. The replay tests that larger class of policies in both adaptive columns.

## All-horizon lower bound and exact first fixed cap-five deadline

The two strips
```
(1,2,1,2,3,1) at prime 11,
(3,2,1,2,3,1) at prime 44257
```
have the same full old right boundary (1,2,1,1,1,1) and different left records. At cap 4 no alternating drive of **any** length separates them. To see this, traverse the finite pair automaton whose state records both current strips and the next parity. Along equal-output paths, discard a branch when the strips merge exactly; a branch with different far-end values would witness separation. The full reachable graph before any such success has 116 nonmerged pair states (including the seed) and no exit with distinct output. Since input selection has identical data for both strips on every branch, this lower bound holds with feedback and the full right boundary public as well.

Cap 5 does eventually work for a global fixed drive, **first at horizon 20**. There are just 18 initial unresolved pairs after comparing the entire right boundary and dropping pairs with identical left records. A state now retains the set of still indistinguishable current pairs and parity. Drop a pair as soon as its far-end values disagree; reject a word as soon as an unresolved pair merges. Equal current unordered pairs can be deduplicated. Breadth-first search reaches the empty set first at length 20, for example with
```
1,2,5,2,1,2,3,4,1,4,5,4,5,2,5,2,1,2,1,2.
```
Here the length includes the propagation delay, not just the choices that can reach the output. The exact cap 5 is attained causally by horizon 12, and cannot ever be undercut.

## Every full-wheel word actually occurs

An independent ordinary prime sieve through 10,000,000 finds 351 width-six windows of consecutive primes starting at a prime at least 11 with each half-gap ≤3. Their set of words is all 48, not just an admissibility superset. The last word to appear in that range is (3,2,3,3,1,3), first at 6,268,957. Thus for this one fixed width and height regime the initial observer class is populated by actual primes, including the all-horizon lower pair. The *probes themselves* remain hypothetical. There is no assertion of a real-prime strategy, a general recognition of longer prime windows, or a uniform height bound.

Archive draws: [the cap-five wheel parity growth split](https://github.com/eliottcassidy2000/math/blob/2174c77f1306eed3ff698583315cf2c78729cac1/research/gilbreath-cap-five-joint-357-wheel-parity-growth-split.md) motivates maintaining both end conditions; [the domino-like inverse carry strip](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/research/gilbreath-inverse-strip-two-mirror-boxes.md) motivates retaining future-distinguishable pairs; [the marked four-output classification](https://github.com/eliottcassidy2000/math/blob/f6435da8b6382c30bb5558a775721aa678965078/research/gilbreath-three-append-sharp-four-output-observability.md) distinguishes an exact loss of observability from a late but usable read.

## Replay

```js




function instance(k,H,mode0,D){
 const bins=[];let ids=0;for(let num=0;num<(H+1)**k;num++){let m=num,s=[];for(let j=0;j<k;j++){s.push(m%(H+1));m=Math.floor(m/(H+1));}if(mode0){if(s.includes(0))continue;if(mode0>1){let ok=true;for(const p of [3,5,7].slice(0,mode0-1)){let a=0,U=1;for(const z of s){a=(a+z)%p;U|=1<<a;}if(U===(1<<p)-1)ok=false;}if(!ok)continue;}}let q=s,L=[],R=[];while(q.length){L.push(q[0]);R.push(q.at(-1));q=q.slice(1).map((v,i)=>Math.abs(v-q[i]));}bins.push({s,L:L.join(),R,id:ids++});}
 function split(list,n){const t=new Map();for(const u of list){const q=u.R.slice(0,n).join();if(!t.has(q))t.set(q,[]);t.get(q).push(u);}return [...t.values()];}
 function run(s,x){let c=s.slice(),o=[];for(let t=0;t<D;t++){for(let j=k-1;j>0;j--)c[j]=Math.abs(c[j-1]-c[j]);c[0]=Math.abs((x[t]??1)-c[0]);if(t>=k-1)o.push(c[k-1]);}return o.join();}
 function solved(list,x){const seen=new Map();for(const {s,L,R} of list){const z=R.join()+"/"+run(s,x);if(seen.has(z)&&seen.get(z)!==L)return false;seen.set(z,L);}return true;}
 function find(cap,p,mode,detail=false){
  function rec(list,x){const t=x.length;if(t===D-k+1)return solved(list,x)?true:null;
   for(let y=p<0?1:((p>>t)&1?1:2);y<=cap;y+=p<0?1:2){const tasks=mode!=="fixed"?(t<5?(mode==="causal"?split(list,t+2):[list]):(()=>{const z=new Map();for(const b of list){const key=b.R.join()+"/"+run(b.s,[...x,y]).split(",").slice(0,t-4).join();if(!z.has(key))z.set(key,[]);z.get(key).push(b);}return [...z.values()];})()):[list],a=[];let ok=true;
    for(const task of tasks){const v=rec(task,[...x,y]);if(v===null){ok=false;break;}if(detail)a.push([task[0].R.slice(0,t+2).join(),v]);}if(ok)return detail?[y,Object.fromEntries(a)]:true;
   }
   return null;
  }const roots=mode==="public"?split(bins,k):mode==="causal"?split(bins,1):[bins];const out={};for(const r of roots){const a=rec(r,[]);if(a===null)return detail?{fail:r[0].R.slice(0,mode==="public"?k:1),n:r.length}:false;if(detail)out[r[0].R.slice(0,mode==="public"?k:1).join()]=a;}return detail?out:true;
 }
 return {find,bins};
}




const known=[[[8,9,9],[6,7,7],[6,7,7]],[[8,8,8],[6,6,6],[6,6,6]],[[7,7,8],[5,5,6],[5,5,6]]];
for(let D=10;D<=12;D++)for(let n=2;n<=4;n++){
 const g=instance(6,3,n,D);
 if(g.bins.length!==[127,52,48][n-2])throw Error("count");
 for(const [i,mode] of ["public","causal","fixed"].entries()){
  const c=known[D-10][n-2][i];
  if(g.find(c-1,85,mode)||!g.find(c,85,mode))throw Error("deadline cap");
 }
}
const {bins}=instance(6,3,4,12),groups=new Map();
for(const b of bins){const R=b.R.join();if(!groups.has(R))groups.set(R,[]);groups.get(R).push(b);}
const F=6**6,enc=v=>v.reduce((p,a,i)=>p+a*6**i,0),end=v=>v/(6**5)|0;
const T=Array.from({length:F},(_,i)=>{
 const v=Array.from({length:6},(_,j)=>(i/6**j|0)%6);
 const b=Array.from({length:5},(_,j)=>Math.abs(v[j+1]-v[j]));
 return Array.from({length:6},(_,x)=>enc([Math.abs(x-v[0]),...b]));
});
const pair=(a,b)=>Math.min(a,b)*F+Math.max(a,b);
function collect(list){const p=[];for(let i=0;i<list.length;i++)for(let j=i+1;j<list.length;j++)
 if(list[i].L!==list[j].L)p.push(pair(enc(list[i].s),enc(list[j].s)));return p;}
function next(P,x){
 const z=[];
 for(const i of P){const a=T[i/F|0][x],b=T[i%F][x];
  if(end(a)!==end(b))continue;if(a===b)return null;z.push(pair(a,b));}
 return [...new Set(z)].sort((a,b)=>a-b);
}
function solve(cap,P){
 P=[...new Set(P)].sort((a,b)=>a-b);
 const L=[{P,x:0,parent:-1,phase:0}],seen=new Set(["0/"+P]);
 for(let i=0;i<L.length;i++){
  const v=L[i];
  if(!v.P.length){const w=[];for(let j=i;L[j].parent>=0;j=L[j].parent)w.push(L[j].x);return {w:w.reverse(),states:L.length};}
  for(let x=1+v.phase;x<=cap;x+=2){const Q=next(v.P,x);if(Q===null)continue;
   const key=(1-v.phase)+"/"+Q;if(!seen.has(key)){seen.add(key);L.push({P:Q,x,parent:i,phase:1-v.phase});}
  }
 }
 return {states:L.length};
}
const lower=collect(groups.get("1,2,1,1,1,1")), all=[...groups.values()].flatMap(collect);
if(lower.length!==1||all.length!==18||solve(4,lower).w||solve(4,lower).states!==116)throw Error("unbounded lower");
const shortest=solve(5,all), probe=[1,2,5,2,1,2,3,4,1,4,5,4,5,2,5,2,1,2,1,2];
if(shortest.w.length!==20||probe.reduce(next,all)?.length!==0)throw Error("fixed deadline");
const N=10_000_000, sieve=new Uint8Array(N+1), actual=new Map();let old=0,w=[],hits=0;
for(let p=2;p<=N;p++)if(!sieve[p]){
 if(p*p<=N)for(let q=p*p;q<=N;q+=p)sieve[q]=1;
 if(old>=11){w.push((p-old)/2);if(w.length>6)w.shift();
  if(w.length===6&&w.every(h=>h<=3)){hits++;const key=w.join();if(!actual.has(key))actual.set(key,p-2*w.reduce((a,b)=>a+b));}}
 old=p;
}
if(actual.size!==48||hits!==351||bins.some(b=>!actual.has(b.s.join())))throw Error("prime realization");
if(actual.get("1,2,1,2,3,1")!==11||actual.get("3,2,1,2,3,1")!==44257)throw Error("prime starts");
console.log({fullWheel:48, primeWindows:hits, fixedCapFiveFirst:shortest.w.length, capFourPairStates:116});

```
