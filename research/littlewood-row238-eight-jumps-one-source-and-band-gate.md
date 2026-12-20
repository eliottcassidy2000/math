# All eight row-238 deadline jumps trace to one gap

On [the doubled actual prime tape](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md), all eight deadline increases from row 174 to 238 have the same dominating raw ancestor: the half-gap **124** at zero-based gap index **10,655,460**, between **191,912,783 and 191,913,031**. This repeats the [single-source phenomenon at the previous cutoff](https://github.com/eliottcassidy2000/math/blob/de4f5c11c73440fc4b5ff9c5eafc20f0cf28b639/research/littlewood-gilbreath-eight-million-six-jumps-one-dominant-gap.md), but with the source already at the rightmost position upon the first failure. In every hot cell, follow its larger parent and subtract the smaller-parent toll. The total toll is the raw source minus the old-deadline height.

| Append | Old → new depth | Height at old depth | Total toll | Initial straight steps from source |
|---:|---:|---:|---:|---:|
| 10,655,461 | 174 → 223 | 27 | 97 | 174 |
| 10,655,462 | 223 → 224 | 2 | 122 | 222 |
| 10,655,469 | 224 → 225 | 2 | 122 | 216 |
| 10,655,470 | 225 → 226 | 2 | 122 | 216 |
| 10,655,493 | 226 → 235 | 5 | 119 | 160 |
| 10,655,496 | 235 → 236 | 2 | 122 | 160 |
| 10,655,497 | 236 → 237 | 2 | 122 | 160 |
| 10,655,498 | 237 → 238 | 2 | 122 | 160 |

## The dangerous side of the band is closed before it can heat up

The actual band's other member is **126**, not 122. As an isolated substitution leaving all other half-gaps unchanged, 126 would force depth 239 at append 10,655,495 and depth 240 at append 10,655,499. It is not a feasible history for the eight-test wheel. Starting at [the forced left checkpoint](https://github.com/eliottcassidy2000/math/blob/3917a54108d3ebc6356f1b16cdf00d4d84e3021f/research/weil-gilbreath-eight-prime-row238-jump-window-online.md), the arrived-band wheel gives a singleton just before the gap, 191,912,783. The upper band member would end at 191,913,035, rejected by **5 alone among the eight tests** (the other prime factors are 23,131,12739).

Even if test 5 is erased, a history that takes 126 **from this predecessor** cannot survive two further bands. In the next {8,10} band, 8 reaches 191,913,051 and fails 3 and 11; 10 reaches 191,913,055 and survives without 5. The following gap is fixed at 1, reaching 191,913,057, which fails both 3 and 7. Thus this specific branch dies more than thirty appends before the isolated substitution would first exceed 238. This does not rule out shifted predecessors under erasure, or certify the whole doubled tape. [Gauss independently replays the whole jump window for the intact bank](https://github.com/eliottcassidy2000/math/blob/4a45d7801f8d639c7224ac5bb09448b7fb4ce932/research/gauss-gilbreath-row238-eight-prime-zero-delay-jump-window.md).

## Local replay

```js
const L=191905000,U=191924000,S=new Uint8Array(U-L),T=new Uint8Array(14000);
for(let p=2;p<T.length;p++)if(!T[p]){
 for(let j=p*p;j<T.length;j+=p)T[j]=1;
 for(let j=Math.ceil(L/p)*p;j<U;j+=p)S[j-L]=1;
}
const P=Array.from({length:U-L},(_,i)=>L+i).filter(p=>!S[p-L]);
const at=P.indexOf(191913031),base=10655461-at,G=P.slice(1).map((p,i)=>(p-P[i])/2);
function cell(end,d,delta=0){
 const lo=end-d-1,a=G.slice(lo,end);
 if(end>=at&&at>lo)a[at-lo-1]+=delta;
 const R=[a];
 for(let j=0;j<d;j++)R.push(R[j].slice(1).map((x,k)=>Math.abs(x-R[j][k])));
 const x=R[d][0];let k=0,toll=0,steps=[];
 if(x>1)for(let j=d;j>0;j--){
  const u=R[j-1][k],v=R[j-1][k+1];toll+=Math.min(u,v);
  steps.push(u>v?'L':'R');if(v>u)k++;
 }
 const straight=steps.reverse().join("").match(/^L+|^R+/)?.[0].length||0;
 return {x,src:base+lo+k,h:a[k],toll,straight};
}
function jumps(delta){
 let d=174,out=[];
 for(let end=at;end<=at+80;end++){
  const a=cell(end,d,delta);if(a.x<=1)continue;
  let old=d;while(cell(end,d,delta).x>1)d++;
  out.push([base+end,old,d,a.x,a.src,a.h,a.toll,a.straight]);
 }
 return out;
}
const A=jumps(0),B=jumps(2);
if(A.length!==8||A.some(x=>x[4]!==10655460||x[5]!==124||x[3]+x[6]!==124)||
 String(A.map(x=>x[7]))!=="174,222,216,216,160,160,160,160"||
 String(B.filter(x=>x[2]>238).map(x=>x.slice(0,3)))!=="10655495,238,239,10655499,239,240")
 throw Error([A,B]);
```

## One admissible sibling edit moves the sharp witness 43 appends

[Cauchy's balanced (6,3)→(4,5) swap](https://github.com/eliottcassidy2000/math/blob/3e9d64d770e6ed335aa7499d37e469765822b26d/research/cauchy-gilbreath-row238-shock-height-ambiguity-prime29.md) keeps the source 124 and passes the old eight tests. It destroys the actual final hot cell at append 10,655,498 (2→0 at row 237), then creates a different hot cell at **10,655,541** (0→2 at row 237). Both hot cells trace to **the same source 124 with toll 122**. On the swapped tape the first four true deadlines are unchanged, but its last two jumps are 226→231 at append 10,655,525 and 231→238 at 10,655,541. Thus the second tape first needs 238 **43 appends later**, even though the intact-wheel *uniform* local deadline is still 238. This tests that named tape only; it does not assert that other possible histories have the same exact height.

The two full integer rows first agree exactly at depth 238. At 237 the only differing starts are 10,655,260 (2→0) and 10,655,303 (0→2), which are precisely the two named right-end appends minus 238. Cauchy's last inflated **maximum** at 196 was restricted to an earlier strip; it is not a last discrepancy for the pair of tapes. Checking the entire affected row 238 suffices for all later rows by the difference recurrence.

Append this replay inside the code block above (or run after it), retaining the same segmented primes. Only starts from `i−238` through `i+1` can be affected at depth 238.

```js
const i=10655467-base, start=i-270, end=i+272;
const R=G.slice(start,end), Z=R.slice();
Z[i-start]-=2;Z[i+1-start]+=2;
const w=[];
for(let d=0;d<=238;d++){
 const D=[];
 for(let j=0;j<R.length-d;j++)if(R[j]!==Z[j])D.push([base+start+j,R[j],Z[j]]);
 if(d>=237)w.push(D);
 for(let j=0;j<R.length-d-1;j++){R[j]=Math.abs(R[j+1]-R[j]);Z[j]=Math.abs(Z[j+1]-Z[j]);}
}
if(JSON.stringify(w)!=="[[[10655260,2,0],[10655303,0,2]],[]]")throw Error(w);
function swapped(end,d){
 const b=end-d-1,a=G.slice(b,end);
 if(i>=b&&i<end)a[i-b]-=2;
 if(i+1>=b&&i+1<end)a[i+1-b]+=2;
 for(let j=0;j<d;j++)for(let k=0;k<d-j;k++)a[k]=Math.abs(a[k+1]-a[k]);
 return a[0];
}
let depth=174,seen=[];
for(let end=at;end<=at+100;end++){
 const n=depth;
 while(swapped(end,depth)>1)depth++;
 if(depth>n)seen.push([base+end,depth]);
}
if(String(seen)!=="10655461,223,10655462,224,10655469,225,10655470,226,10655525,231,10655541,238")
 throw Error(seen);
```
