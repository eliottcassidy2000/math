# Packed moving shelves replay the 100-million Gilbreath certificate

The [four 100-million shelves](https://github.com/eliottcassidy2000/abstract-structures/blob/72c4caa46db102e8e65b82db7c3b27050951a3ef/abstract-concepts/gilbreath-four-shelves-through-100m-and-first-hot-frontier.md) also pass the [moving sparse packed verifier](https://github.com/eliottcassidy2000/math/blob/c609a0a09447d4f7c50bac50f25e5a4604564c26/research/gilbreath-moving-sparse-checkpoints-packed-four-million-wall.md). I replayed it with checkpoints
```
0,1,2,3,4,5,6,7,8,12,20,28,44,76,124,171.
```
The cap-two shelves at 0,7,28,171 cover every one of the **5,761,453** normalized wall positions through prime **99,999,989**. The exact shelf intervals are [0,6], [7,28], [28,1828], and [171,5761452]. This independently replays the same finite certificate, not a new range or a prime-wall conjecture proof.

The replay used **125,888,152 adjacent integer differences**, versus **985,193,601** for folding all rows through 171 on the same prefix, about **87.2% fewer**. It additionally used 12,298,912 direct clean parent queries (46,066,624 scalar Pascal taps), 4,321,050 packed word XORs, and 28,908,800 clean restart entries. These counts are not a wall-clock claim. Only 408 entries exceed two at the restart depth 124, so the last 47 rows require just 170,562 integer differences. The memory-efficient sieve stores composite indicators as bits and keeps just the half-gap tape rather than a full array of primes.

The exact clean interfaces and snapshot proof are in the four-million verifier. Every dirty cell is computed with its two true parents, and clean cells at a restart come from the packed Pascal oracle. No assumption about cooling or density affects correctness: these facts affect only the measured number of differences.

```js
function replay(){
const limit=100_000_000,S=new Uint8Array((limit>>>3)+1),gaps=new Int32Array(5_800_000);
let prevPrime=0,n=0;for(let x=3;x<=limit;x+=2)if(!(S[x>>>3]&(1<<(x&7)))){if(prevPrime)gaps[n++]=(x-prevPrime)/2;prevPrime=x;if(x*x<=limit)for(let j=x*x;j<=limit;j+=2*x)S[j>>>3]|=1<<(j&7);}
let w=gaps.subarray(0,n),N=w.length;
const path=[0,1,2,3,4,5,6,7,8,12,20,28,44,76,124,171];
let stats={diffs:0,dirty:0,cleanReads:0,taps:0,packedXor:0,unpacked:0,restarts:[]},checks=[];
function addShelf(d){let k=0;while(k<w.length&&w[k]<=2)k++;if(w[0]===1&&k)checks.push([d,d+k-1]);}
addShelf(0);
for(let pi=1;pi<path.length;pi++){
 const d=path[pi-1], h=path[pi]-d;
 if(h===1){for(let j=0;j<w.length-1;j++){w[j]=Math.abs(w[j+1]-w[j]);stats.diffs++;}w=w.subarray(0,-1);addShelf(path[pi]);continue;}
 const odd=new Int32Array(w.length+1),bad=new Int32Array(w.length+1),sites=[];
 for(let j=0;j<w.length;j++){odd[j+1]=odd[j]+(w[j]&1);bad[j+1]=bad[j]+(w[j]>2);if(w[j]>2)sites.push(j);}
 const dirty=(j,t)=>bad[j+t+1]>bad[j];
 function clean(j,t){
  stats.cleanReads++;const hasOdd=odd[j+t+1]>odd[j];let z=0;
  for(let q=t;;q=(q-1)&t){z^=hasOdd?w[j+q]&1:(w[j+q]>>1)&1;stats.taps++;if(q===0)break;}
  return hasOdd?z:2*z;
 }
 let prev=new Int32Array(w.length),cur=new Int32Array(w.length),dirtyAt0=stats.dirty;
 for(let t=1;t<=h;t++){
  const last=w.length-t-1,ranges=[];
  for(const j of sites){const lo=Math.max(j-t,0),hi=Math.min(j,last);if(lo>hi)continue;const r=ranges.at(-1);if(r&&lo<=r[1]+1)r[1]=hi;else ranges.push([lo,hi]);}
  for(const [lo,hi] of ranges)for(let j=lo;j<=hi;j++){
   const a=t===1?w[j]:dirty(j,t-1)?prev[j]:clean(j,t-1),b=t===1?w[j+1]:dirty(j+1,t-1)?prev[j+1]:clean(j+1,t-1);
   cur[j]=Math.abs(a-b);stats.diffs++;stats.dirty++;
  }
  [cur,prev]=[prev,cur];
 }
 const a=new Uint32Array(Math.ceil(w.length/32)+1),b=new Uint32Array(a.length);
 for(let j=0;j<w.length;j++){a[j>>>5]|=(w[j]&1)<<(j&31);b[j>>>5]|=((w[j]>>>1)&1)<<(j&31);}
 // In-place left-to-right XOR with a right shift: all sources not behind the destination.
 for(let s=1;s<=h;s*=2)if(h&s){const W=s>>>5,B=s&31;
  for(const z of [a,b])for(let j=0;j<z.length-1;j++){const k=j+W;
   const r=B?(z[k]>>>B)|((z[k+1]??0)<<(32-B)):(z[k]??0);
   z[j]^=r;stats.packedXor++;
  }
 }
 const nn=w.length-h,out=new Int32Array(nn);
 for(let j=0;j<nn;j++){
   if(dirty(j,h)){out[j]=prev[j];continue;}
   const hasOdd=odd[j+h+1]>odd[j];out[j]=hasOdd?(a[j>>>5]>>>(j&31))&1:2*((b[j>>>5]>>>(j&31))&1);stats.unpacked++;
 }
 stats.restarts.push([d,d+h,sites.length,stats.dirty-dirtyAt0]);w=out;addShelf(path[pi]);
}
for(const [a,b]of [[0,6],[7,28],[28,1828],[171,N-1]])if(!checks.some(([x,y])=>x===a&&y>=b))throw Error("missing shelf");
return {N,prevPrime,...stats,checks:checks.filter(([d])=>[0,7,28,171].includes(d))};}
console.log(replay());
```
