# Two-label optimal square-sum stitches at 144 and 1440

Let the board be `[1,k²−1]`. Keep **every** edge of sums `a=k²` and `b=(k+1)²`. Exactly `k` additional edges are needed for a Hamilton path retaining these slices. Here we classify the paths that attain this floor using at most two other square sums, counting up to reversal.

At `k=1440` there are **exactly five** such paths on the 2,073,599-vertex board:

| Stitch sums | End other than 1,036,800 | Stitch counts in the given order |
|---|---:|---:|
| 144, 3025 | 72 | 71, 1369 |
| 841, 3721 | 1 | 419, 1021 |
| 841, 3721 | 2881 | 420, 1020 |
| 1089, 3969 | 1 | 543, 897 |
| 1089, 3969 | 2881 | 544, 896 |

The first is [Littlewood's wrap construction](https://github.com/eliottcassidy2000/math/blob/127d15d8527ebc4d317b18f41f730945189694b5/research/littlewood-square-sum-chord-two-square-wrap-stitches-1440.md). Its stitch sums differ by `h=2k+1=2881`. In the two new palettes the sums differ instead by `h−1=2880`: `61²−29²=32·90` and `63²−33²=30·96`. Leave either extreme small port unmatched. On the remaining contiguous interval, the new stitches form a reflection modulo 2880, with no fixed points because the lower sum is odd. The retained slices still reflect modulo 2881. This is a concrete way to use two different moduli, not a consequence of the single-modulus rotation test; connectivity is checked on the joined marked ports.

At `k=144` there are **19** paths. Seventeen leave the high port 10,368 unmatched: the single all-289 path, and two-label paths with palettes (256,400), (289,324), (289,361), (289,400), (289,484), (289,576), in counts 3, 5, 4, 2, 1, 1, respectively. The two other paths use the high port, one for (289,10404) and one for (289,10609). Here 144 and 1440 play the same role, as the stitch budget, not the disk radius.

## Completeness and replay

Use the [literal radius-chord port theorem](https://github.com/eliottcassidy2000/math/blob/127d15d8527ebc4d317b18f41f730945189694b5/research/literal-radius-chord-two-slice-square-sum-stitch-floor.md). Compress the two retained slices to a matching A on the physical ports `[1,h]` and the unique high port H, half the even one of a and b. A reflects `r ↦ a−r modulo h`, pairing the unique fixed residue with H. Compression preserves connectivity and the endpoints of every proposed lift.

For a pair of stitch sums s<t, the union of their two matchings is a forest of paths: any possible cycle would have even length and alternate the two sums, but each two-step traversal translates by the same nonzero t−s or its negative. To take k stitches, delete exactly two unmatched ports. The surviving segments must have even length and then their perfect matchings are forced. If there are two odd paths, delete at an even zero-based index from each. If all paths are even, both deletions are on the same path at an even index followed by an odd index. No other parity pattern allows exactly two deletions. This exhausts the stitch matchings before testing connectivity with A.

The scans consider all square sums between distinct small ports, and from H to a small port. A pair can be rejected if it has fewer than k edges or covers fewer than 2k ports. A single-label solution occurs in the two-label scan by allowing an unused extra label; count a single used sum and endpoint pair just once. At 1440, 394 label pairs pass the prefilter and just the displayed three admit any matching of size 1440. All five resulting matchings connect. An independent full-board traversal of each records 1,036,799 lower and 1,035,359 upper edges, plus the tabled stitches.

Archive mechanisms: [clock versus physical address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) motivates keeping port representatives rather than only residue orbits; [period versus an exact return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) distinguishes the two modular reflections from the actual traversal; [incidence versus aggregate readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) motivates keeping individual stitch endpoints rather than their counts. The census is not a Collatz descent, Gauss discrepancy, or Chan–Pak bound.

```js
function scan(k,high){
const a=k*k,h=2*k+1,b=a+h,H=(a%2?b:a)/2, V=Array.from({length:h},(_,j)=>j+1);if(high)V.push(H);
const vs=new Set(V), A=Object.fromEntries(V.slice(0,h).map(i=>[i,((a-i-1)%h+h)%h+1]));
const fixed=V.find(i=>A[i]===i); A[fixed]=H; A[H]=fixed;
const L=[];for(let i=2;i*i<=2*h-1;i++)L.push(i*i);
if(high)for(let i=Math.floor(Math.sqrt(H))+1;i*i<=H+h;i++)if(i*i!==a&&i*i!==b)L.push(i*i);
const adj=L.map(s=>new Map(V.filter(i=>i!==s-i&&vs.has(s-i)).map(i=>[i,s-i])));
let candidates=0,covers=[],wins=[];
for(let si=0;si<L.length;si++)for(let ti=si+1;ti<L.length;ti++){
const S=adj[si],T=adj[ti],s=L[si],t=L[ti];
if(S.size+T.size<2*k||new Set([...S.keys(),...T.keys()]).size<h-1)continue;
candidates++;
const jobs=[],seen=new Set();
for(const i of V){
if(seen.has(i)||(S.has(i)&&T.has(i)))continue;
let p=0,j=i,path=[i];
while(true){let w=S.get(j);if(!w||w===p)w=T.get(j);if(!w||w===p)break;path.push(w);p=j;j=w;}
for(const x of path)seen.add(x);jobs.push(path);
}
if(seen.size!==V.length)throw Error("cycle");
const odd=jobs.map((p,i)=>p.length%2?i:-1).filter(i=>i>=0);
const U=high?2:1; if(odd.length>U)continue;
let tests=0;
function test(cuts){
tests++;
const B={}; const endpoints=[];
jobs.forEach((path,r)=>{
let last=0;
for(const c of [...(cuts[r]??[]),path.length]){
for(let j=last;j<c;j+=2){const u=path[j],v=path[j+1];B[u]=v;B[v]=u;}
if(c<path.length)endpoints.push(path[c]);
last=c+1;
}
});
if(!high)endpoints.push(H);
let x=endpoints[0],count=1;
while(true){const y=A[x]; count++;x=B[y];if(!x)break;count++;}
if(count===h+1){const sN=Object.entries(B).filter(([i,j])=> +i+j===s).length/2;wins.push([s,t,endpoints,sN,k-sN]);}
}
if(odd.length===U){
const cuts={};function f(i){if(i===odd.length)return test(cuts);const p=odd[i];for(let j=0;j<jobs[p].length;j+=2){cuts[p]=[j];f(i+1);}} f(0);
}else if(high&&!odd.length){
jobs.forEach((path,r)=>{for(let i=0;i<path.length;i+=2)for(let j=i+1;j<path.length;j+=2)test({[r]:[i,j]});});
}
if(tests)covers.push([s,t,tests]);
}
return {k,high,H,palette:L,candidates,covers,wins};
}

function full(k,s,t,e) {
  const a=k*k, h=2*k+1, b=a+h, n=a-1, H=(a%2?b:a)/2;
  const B=new Int32Array(h+1), seen=new Uint8Array(n+1);
  for(let x=1;x<=h;x++) if(x!==e){
    const choices=[s-x,t-x].filter(y=>y>=1&&y<=h&&y!==x&&y!==e);
    if(choices.length!==1) throw Error("not a reflection");
    B[x]=choices[0];
  }
  let oldLo=0, oldHi=0, lo=0, hi=0, prev=0, x=H;
  for(let count=1;count<=n;count++){
    if(x<1||x>n||seen[x]) throw Error("invalid visit");
    seen[x]=1;
    const next=[a-x,b-x,x<=h?B[x]:0].filter(y=>y>=1&&y<=n&&y!==x&&y!==prev);
    if(count===n){if(x!==e||next.length)throw Error("wrong terminal");break;}
    if(next.length!==1)throw Error("wrong degree");
    const y=next[0], sum=x+y;
    if(sum===a)oldLo++; else if(sum===b)oldHi++;else if(sum===s)lo++;else if(sum===t)hi++;else throw Error("wrong sum");
    prev=x;x=y;
  }
  return [oldLo,oldHi,lo,hi];
}
for (const k of [144,1440]) {
  const r=scan(k,true), seen=new Set();
  const wins=r.wins.filter(([s,t,ends,j,l])=>{
    const key=JSON.stringify([j?s:0,l?t:0,[...ends].sort((a,b)=>a-b)]);
    if(seen.has(key)) return false;
    seen.add(key);return true;
  });
  if(wins.length!==(k===144?19:5)) throw Error("wrong census");
  console.log(k,r.candidates,wins);
  if(k===1440) for(const [s,t,[e],j,l] of wins){
    const replay=full(k,s,t,e);
    if(String(replay)!==String([1036799,1035359,j,l])) throw Error("bad full replay");
  }
}
```
