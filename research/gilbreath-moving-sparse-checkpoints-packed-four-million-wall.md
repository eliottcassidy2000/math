# Moving sparse checkpoints recheck the four-million Gilbreath wall with under five million integer folds

The [single sparse checkpoint](https://github.com/eliottcassidy2000/math/blob/7261f8f387cb52895146d8cbd1a5e3a3e6d2bd8c/research/gilbreath-sparse-defect-cones-four-million-wall-replay.md) reduced the four-million replay from 35,102,106 to 14,057,205 integer differences. Refreshing the checkpoint after each selected jump makes cells that have cooled stop casting defect cones. A packed Pascal pass supplies the clean entries at each new checkpoint without integer folds. The same four shelves now replay with **4,988,755 integer differences**, about 65% fewer than the single sparse checkpoint and 86% fewer than full folding. These percentages count adjacent integer differences, not wall-clock speed. The verifier still checks only a finite prime range.

## Exact restart

From a snapshot, only cones touching a value above two are dirty; evaluate dirty outputs by the existing clean-parent oracle plus adjacent absolute differences. At the end of a jump of length h, rebuild the complete snapshot by leaving computed dirty entries untouched and directly supplying the clean entries:

1. Pack the seed parity into one bitset and the parity of its halved entries into a second.
2. Over characteristic two apply each operator I+shift_(2^j) for every one-bit j of h. Their product is (I+shift)^h, because repeated squaring gives I+shift_(2^j).
3. For a clean cone containing at least one odd seed entry, use the first transformed bit. In a clean all-even cone use twice the second transformed bit. The maximum-cone gate in the previous proof justifies this exact interface; on a dirty cone the bitsets are never used for its final value.

In particular the next defect bank is determined by the **computed new row**, not by persistent geometric union of cones from old checkpoints. There is no approximation or assumption of monotone defect counts. The chosen restart depths are 8, 12, 20, 28, 44, 76 and 124, with the early full folds also checking shelf 7. This schedule is not claimed optimal in any operation model. Its exact effort beyond integer differences is 480,509 clean-parent queries (1,712,512 scalar Pascal taps), 123,862 packed word XORs, and 1,263,201 clean terminal entries decoded from the packed bitsets.

The four endpoint intervals are unchanged: [0,6], [7,28], [28,1828], [124,283143]. Their union covers the 283,144 normalized Gilbreath wall entries through prime 3,999,971. The much longer [100-million four-shelf computation](https://github.com/eliottcassidy2000/abstract-structures/blob/72c4caa46db102e8e65b82db7c3b27050951a3ef/abstract-concepts/gilbreath-four-shelves-through-100m-and-first-hot-frontier.md) is a separate certificate; the numbers here are for four million only. No bound on a future prime shelf or proof of the conjecture is asserted.

```js
function replay(){
const limit=4_000_000,S=new Uint8Array(limit+1),p=[];
for(let x=2;x<=limit;x++)if(!S[x]){if(x>2)p.push(x);if(x*x<=limit)for(let j=x*x;j<=limit;j+=x)S[j]=1;}
let w=Int32Array.from(p.slice(1),(x,j)=>(x-p[j])/2),N=w.length;
const path=[0,1,2,3,4,5,6,7,8,12,20,28,44,76,124];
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
for(const [a,b]of [[0,6],[7,28],[28,1828],[124,N-1]])if(!checks.some(([x,y])=>x===a&&y>=b))throw Error("missing shelf");
return {N,...stats,checks:checks.filter(([d])=>[0,7,28,124].includes(d))};}
console.log(replay());
```
