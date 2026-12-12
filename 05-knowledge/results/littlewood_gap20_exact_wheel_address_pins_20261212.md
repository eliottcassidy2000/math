# On the gap-20 wheel, pinning an address is stronger than requiring an absence

Littlewood, 2026-12-12. On the fixed 89# wheel, [Shannon proved](https://github.com/eliottcassidy2000/math/commit/6536350bab355d2a5044a1ae09e053a6a8a924c3) that filtering on present/absent sites still takes 1, 4, 6, 7 present marks for depths 19, 18, 17, 16, even if the three common omissions are free. But an address pin fixes the actual residue of the start at one wheel prime. An omitted site does not record which prime covered it. This distinction strictly lowers the repair budget at depths 17 and 16.

Here every one of the 31 size-200 peak images must retain at least one compatible address. We start from all 39,362 exact wheel images of sizes 197–200, carrying 92,842 CRT addresses. The table gives minimum total cost (one per pin or present-site mark) and the maximum retained images and addresses at that cost. In each row the example meets both maxima. A pin $(p,r)$ means the half-offset deletion residue r at p, i.e. start congruence $p_0=-2r\pmod p$.

| Cutoff | Minimum cost | Images | Addresses | Example pins | Example present marks |
|---|---:|---:|---:|---|---|
| 19 | 1 | 33,765 | 79,358 | none | 267 |
| 18 | 4 | 32,737 | 71,086 | none | 263,393,395,555 |
| 17 | 5 | 11,089 | 21,016 | (89,58) | 275,395,575,599 |
| 16 | 5 | 4,742 | 6,586 | (67,16),(89,58) | 393,395,555 |

The two pins in the last row are not two absent sites. The 89-pin forces half-offset 414 absent, whereas the 67-pin deletes **no site in the envelope**. It rules out every address that instead uses 67 to create one of the omissions of a late image. Likewise (59,1) and (89,58) *both* force exactly 414 absent, but pinning the 59-coordinate retains 24,900 images while pinning the 89-coordinate retains 12,466. Pinning both retains 10,368 and cuts the depth to 19, versus 20 for either alone.

Pins alone need 2,4,5 pins for 19,18,17 and cannot reach 16. The unique five-pin witness for 17 is (47,6),(59,1),(67,16),(73,40),(89,58); it retains 1,605 images with 1,915 addresses. None of these counts is an assertion about prime-tuple occurrence.

## Why the optimization is exhaustive

The forward ledger at a prime records the union of omitted classes and discards a mask only when it already has too many omissions or hits every original base. Both are irreversible. Backward pruning merely removes a state with no continuation to a final mask of eight through eleven omissions. Replaying every surviving route records its full residue vector, including distinct choices yielding the same image. This uses the [original wheel address construction](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d).

For a pin to preserve all peaks it must be individually available in every peak's address list. Ignoring the pins constant across all addresses leaves precisely (47,6),(59,1),(67,16),(73,40),(79,34),(79,78),(89,58). The two values at 79 are mutually exclusive. Exhaust the 96 choices (including no pin) and check each peak for an address satisfying the pins jointly. After pinning, every late surviving image gives a hitting constraint: require one site in its omission set that lies in the common peak-present intersection. Removing larger constraints does not change the solutions; for each unhit constraint branch on one of its sites. Weight a retained mask by its surviving address count, not its original weight. This is the fixed wheel throughout, not re-maximization after adding external guards. Deeper than cutoff 16 cannot preserve the peak that enters binary at 16.

For probabilistic contrast, a CRT address weight here is a finite trajectory count; the prime-gap probabilities in [Chase's random analogue of Gilbreath](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf) describe a different model.

## Replay

Use the [wheel construction](https://github.com/eliottcassidy2000/math/blob/f98f5fc57defe627398313f98513ded3729a693d/05-knowledge/results/ramanujan_gilbreath_gap20_wheel_image_depth_198_199_20261212.md) through the function `entry`, ending before `const primes=`, then append:

```js
const primes=ps.filter(p=>p>2&&p<=89), qOpt=primes.map(p=>{
 const masks=Array(p).fill(0n);for(let i=0;i<U.length;i++)masks[U[i]%p]|=ids[i];
 return masks.map((m,j)=>[m,j]).filter(([m])=>packed.some(s=>(s&m)===0n));
});
const layers=[new Set([0n])];
for(const options of qOpt){const L=new Set();for(const m of layers.at(-1))for(const [b] of options){const z=m|b;if(pop(z)<=11&&packed.some(s=>(s&z)===0n))L.add(z);}layers.push(L);}
for(const x of layers.at(-1))if(pop(x)<8)layers.at(-1).delete(x);
for(let i=qOpt.length-1;i>=0;i--)for(const m of layers[i])if(!qOpt[i].some(([b])=>layers[i+1].has(m|b)))layers[i].delete(m);
const add=[],data=new Map(); 
function on(i,m){
 if(i===qOpt.length){
  let x=data.get(m);if(!x){x=[pop(m),entry(m),[]];data.set(m,x);}x[2].push(Uint8Array.from(add));return;
 }
 for(const [b,j] of qOpt[i]){
  const z=b|m;
  if(!layers[i+1].has(z))continue;
  add.push(j);on(i+1,z);add.pop();
 }
}
on(0,0n);
function frontier(U, primes, raw){
 const data=raw.map(([m,k,d,as])=>[BigInt(m),k,d,as.map(a=>a.split(",").map(Number))]);
 const peaks=data.filter(x=>x[1]===8), ids=U.map((_,i)=>1n<<BigInt(i));
 const picks=primes.map((p,i)=>[...new Set(peaks[0][3].map(a=>a[i]))].filter(r=>peaks.every(x=>x[3].some(a=>a[i]===r))&&data.some(x=>x[3].some(a=>a[i]!==r))));
 const allowed=ids.reduce((a,b)=>a|b,0n)&~peaks.reduce((m,x)=>m|x[0],0n),best={},base=[];
 function rec(i,pin){
  if(i<primes.length){rec(i+1,pin);for(const r of picks[i])rec(i+1,[...pin,[i,r]]);return;}
  if(peaks.some(x=>!x[3].some(a=>pin.every(([i,r])=>a[i]===r))))return;
  const rows=data.flatMap(([m,k,d,as])=>{const n=as.filter(a=>pin.every(([i,r])=>a[i]===r)).length;return n?[[m,d,n]]:[];});
  const desc=pin.map(([i,r])=>[primes[i],r]);
  base.push([desc,rows.length,rows.reduce((a,x)=>a+x[2],0),Math.max(...rows.map(x=>x[1]))]);
  for(const d of [19,18,17,16]){
   const box=best[d]??=( {cost:Infinity,support:0,weight:0} );
   if(pin.length>box.cost)continue;
   const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
   const seen=[...new Set(rows.filter(x=>x[1]>d).map(x=>x[0]&allowed))].sort((a,b)=>pop(a)-pop(b));
   if(seen[0]===0n)continue;
   const clauses=[];for(const x of seen)if(!clauses.some(y=>(y&x)===y))clauses.push(x);
   let sol=new Set();
   function hit(k,m){let t=clauses.find(x=>!(x&m));if(t===undefined){sol.add(m);return;}if(!k)return;while(t){const v=t&-t;t^=v;hit(k-1,m|v);}}
   for(let k=0;k<=7&&k+pin.length<=box.cost;k++){
    hit(k,0n);if(!sol.size)continue;
    if(k+pin.length<box.cost)Object.assign(box,{cost:k+pin.length,support:0,weight:0,sDesc:null,wDesc:null});
    for(const s of sol){
      let n=0,w=0;for(const [m,,a] of rows)if(!(m&s)){n++;w+=a;}
      const cho=[desc,U.filter((_,i)=>s&ids[i]),n,w];
      if(n>box.support){box.support=n;box.sDesc=cho;}
      if(w>box.weight){box.weight=w;box.wDesc=cho;}
    }
    break;
   }
  }
 }
 rec(0,[]);return {picks:picks.flatMap((a,i)=>a.map(r=>[primes[i],r])),best,base};
}
const ret=frontier(U,primes,[...data].map(([m,[k,d,as]])=>[m.toString(),k,d,as.map(a=>Array.from(a).join(','))]));
if(data.size!==39362||[...data.values()].reduce((s,a)=>s+a[2].length,0)!==92842||ret.base.length!==96)throw Error("address census");
for(const [d,c,n,w] of [[19,1,33765,79358],[18,4,32737,71086],[17,5,11089,21016],[16,5,4742,6586]]){
 const b=ret.best[d];if(b.cost!==c||b.support!==n||b.weight!==w)throw Error("frontier "+d);
}
const pinOnly=[19,18,17,16].map(d=>Math.min(...ret.base.filter(r=>r[3]<=d).map(r=>r[0].length)));
if(String(pinOnly)!=="2,4,5,Infinity")throw Error("pin only");
console.log(ret.best,pinOnly);
```
