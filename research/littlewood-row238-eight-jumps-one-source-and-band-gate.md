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
