# Two noisy span residues need exactly one fresh bit with both endpoints pinned

In the cap-14 translated-cone model (ordinary gaps at most 14, at most two above 8), assume width at least five. Keep top parity, all direction signs including ties, and **both endpoint half-gaps** trustworthy. For physical span residues mod 5 and 7, if one residue may be arbitrarily wrong, one transcript-selected fresh second-bit cell is sufficient for **full word recovery**. It is necessary even for the first-positive-hot label on genuine consecutive primes. With **no fresh bits**, three residue reports are necessary and sufficient against one error; the smallest pairwise coprime physical moduli are (5,7,9).

## Exact pinned collision bank

Filter the [all-width direction collision recursion](./gilbreath-span-collisions-are-unit-endpoint-transfers.md) to equal first and last half-gap but do not filter on span. Among widths at least five, the 53 surviving unordered word pairs have absolute physical span differences precisely {4,8,12}. Of these, 25 disagree in their first-positive-hot label. Absolute differences 4 and 8 occur at width five and 12 first at width six for unlike labels on the wheel. The frontier is empty beyond width 15 even before pins, so the census is all-width. These are upper certificates on necessary wheel templates; the sharp lower witnesses below are actual primes.

Consequently either modulus 5 or 7 alone, when truthful, identifies the full word within the trusted pinned fiber. With one possible corruption, keep the union of their two candidate sets, of size at most two. If both point to distinct possibilities, choose any second-bit site separating them. Such a site must exist here: any two cap-14 words in the same trusted pinned fiber with equal top-row second bits would differ entrywise by multiples of 4 in the half-gaps. This particular bank has no such pair, as the replay verifies directly. Thus a fresh site can be chosen on the top boundary itself. The true word was not discarded because at least one residue was truthful.

With only two residues and one possible error, the mixed transcript of any two different candidates (first residue from one, second from the other) is feasible under either world. The same impossibility of correcting two symbols holds even without insisting that the moduli be coprime. With three, one error is correctable iff every unlike-label pair differs at all three residue positions. This follows from the radius-one Hamming balls, and the same argument gives full word recovery with (5,7,9), since no modulus divides 4,8, or 12. Conversely all three span differences occur on actual unlike-label pairs, so **each** physical modulus used in any three-symbol solution must divide none of those three differences. The three smallest individually eligible moduli are 5,7,9, already pairwise coprime.

## Actual consecutive-prime windows

Depth starts at 1 and the label “none” is unhit on the available cone.
```
width  starts               half-gap words             spans   first hot
5      19471 | 5381          33363 | 33343               36|32   3|none
5      139387 | 5683         32673 | 32453               42|34   2|none
6      4946009 | 3479873     453435 | 451215             48|36   none|2
```
In the first row the report (1 mod 5, 4 mod 7) can come from either word with one bad residue: 36 and 32 have reports (1,1) and (2,4). Read the second bit of the fourth half-gap (6 versus 4) to resolve it. Both endpoint half-gaps are 3 and the full direction logs and top parity agree. Width five is the first width in the stated model.

## Replay

```js
function audit(C,N=37,K=2){
function key(w){let a=w,t=w.map(x=>x%2).join("")+"/";while(a.length>1){a=a.slice(1).map((x,i)=>x-a[i]);t+=a.map(x=>1+Math.sign(x)).join("");a=a.map(Math.abs);}return t;}
function ok(w){if(w.filter(x=>x>4).length>K)return false;const B=[0];for(const x of w)B.push(B.at(-1)+2*x);
return [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>p<=B.length).every(p=>new Set(B.map(x=>x%p)).size<p);}
let cur=new Map();for(let a=1;a<=C;a++)for(let b=a+2;b<=C;b+=2)cur.set(a+":"+b,[[a],[b]]);
let counts=[],ex={},pinned=[],pairs=[];for(let n=1;n<=N&&cur.size;n++){
 let c=Array(8).fill(0),d=Array(8).fill(0);
 for(const [u,v] of cur.values()){
  const pin=+(u[0]===v[0])+2*+(u.at(-1)===v.at(-1))+4*+(u.reduce((s,x,i)=>s+x-v[i],0)===0);
  function hit(w){while(w.length){if(w[0]>1)return w.length;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 0;}
  // start at positive depth; distance in depth is encoded by remaining length.
  const hu=hit(u.slice(1).map((x,i)=>Math.abs(x-u[i]))),hv=hit(v.slice(1).map((x,i)=>Math.abs(x-v[i])));
  pairs.push([n,u,v,hu,hv]);c[pin]++;if(hu!==hv)d[pin]++;if(pin&4)pinned.push([n,u,v,hu,hv]);
  for(let mask=0;mask<8;mask++)if((mask&pin)===mask){ex[mask]??=[n,u,v,hu,hv];if(hu!==hv)ex[mask+8]??=[n,u,v,hu,hv];}
 }
 counts.push([n,c,d]);const nxt=new Map,cache=new Map;
 function read(x){const s=x.join(",");if(!cache.has(s))cache.set(s,ok(x)?key(x):null);return cache.get(s);}
 for(const [u,v] of cur.values())for(let a=1;a<=C;a++)for(let b=a%2||2;b<=C;b+=2)for(const left of [false,true]){
 const x=left?[a,...u]:[...u,a],y=left?[b,...v]:[...v,b],s=x.join(","),t=y.join(","),id=s<t?s+":"+t:t+":"+s;
 if(nxt.has(id))continue;const k=read(x);if(k!==null&&k===read(y))nxt.set(id,[x,y]);}
 cur=nxt;
 }return {C,K,counts,ex,pinned,pairs};}


const bank=audit(7,17);
const absd=(u,v)=>Math.abs(u.reduce((s,x,i)=>s+(x-v[i])/2,0));
const T=bank.pairs.filter(([n,u,v])=>n>=5&&u[0]===v[0]&&u.at(-1)===v.at(-1));
const ds=[...new Set(T.map(([n,u,v])=>absd(u,v)))].sort().join();
if(bank.counts.length!==15||T.length!==53||ds!=="1,2,3"||T.filter(x=>x[3]!==x[4]).length!==25)throw "bank";
if(T.some(([n,u,v])=>u.every((x,j)=>((x>>1)&1)===((v[j]>>1)&1))))throw "top bit";
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
function check(p,w){if(!prime(p))throw p;for(const g of w){for(let j=1;j<2*g;j++)if(prime(p+j))throw [p,j];p+=2*g;if(!prime(p))throw p;}}
for(const [p,q,u,v] of [[19471,5381,[3,3,3,6,3],[3,3,3,4,3]],[139387,5683,[3,2,6,7,3],[3,2,4,5,3]],[4946009,3479873,[4,5,3,4,3,5],[4,5,1,2,1,5]]]){
 check(p,u);check(q,v);
 if(!T.some(([n,a,b,h,g])=>h!==g&&[a.join(),b.join()].sort().join("|")===[u.join(),v.join()].sort().join("|")))throw "witness";
}
```
This is a fault budget for translated capped cones with two exact pins, not a prime-2 wall result. The [palindrome interval certificates](./chord-palindrome-fixed-scale-linear-component-screen.md) likewise distinguish a pair census from the overlapping-conflict recovery cost. The [three-symbol span tag](./gilbreath-cap14-one-corrected-span-trit-mixed-faults.md) instead took the span tag as trusted and the fresh bits as noisy; neither model substitutes for the other.
