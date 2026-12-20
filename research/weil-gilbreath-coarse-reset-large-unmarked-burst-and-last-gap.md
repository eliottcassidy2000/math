# A coarse Gilbreath reset survives a large unmarked burst and then an even larger gap

Start from the [coarse whole-row reset](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md) on the first 32,768 consecutive half-gaps, ending at prime 386,119. [Cauchy's extension](https://github.com/eliottcassidy2000/math/blob/86b9c8bcddb04f3ac8b32c2e337712e5193bef06/research/cauchy-gilbreath-coarse-reset-robust-unseen-appends.md) treats many modest gaps or one large gap. The following gives different tradeoffs: a **burst of several large unmarked gaps**, followed by one still larger gap. No new magnitude or parity is read.

| Burst length | Maximum each burst half-gap may take | Then one more half-gap at most |
|---:|---:|---:|
| 1 | 4,485 | 16,351 |
| 2 | 2,977 | 16,336 |
| 3 | 2,224 | 16,162 |
| 4 | 1,764 | 16,156 |
| 5 | 1,461 | 16,032 |
| 6 | 1,260 | 16,224 |
| 7 | 1,106 | 16,191 |
| 8 | 974 | 16,202 |

Each row means one common guarantee over **every** coarse completion and every nonnegative choice of all indicated future gaps. Each burst cap is largest for this particular parity-tree test, not asserted optimal for the underlying gap process. The last-gap caps need not be monotone across rows, because they are minima of different parity readout sets at different lengths.

## The marked suffix recurrence

A right diagonal A_t consisting of nonnegative heights drives the new one when a gap z arrives: X_0=z, X_(t+1)=|X_t−A_t|. The entire array remains bounded by U, the maximum of the coarse top cap and any caps used during the burst. If the old diagonal is known binary from index r, then after encountering U−1 ones in those drivers the new diagonal is binary at and after the output right index one past the last charged driver. Indeed each 1 reduces any value above 1 by one, a 0 leaves it unchanged, and after the value is binary both drivers preserve that property. Thus an upper bound on cooling consumes only named 1s in the certified suffix, not on the full diagonal.

The old full parity vector is known from the raw colors by a subset-zeta transform. The new full vector has just two possibilities: its first bit is the new parity (unread), and each successive bit XORs the preceding new bit with the old driver bit. Keep the two options separate as paths in a binary tree. On each branch compute the first index after U−1 old suffix ones, and use it as the new suffix mark. This captures worst-case magnitude and **every** parity path without enumerating gap magnitudes. If any branch runs out of ones, the certificate reports failure, not a counterexample.

At a terminal branch let K be the count of ones in its certified suffix. If K+1≥U, pull [0,1] backwards through the existing diagonal. The binary suffix expands the interval to [0,K+1]; any earlier driver a≤U then expands [0,s] to [0,s+a], since a≤s. Consequently the true safe interval for that exact diagonal is [0,1+ΣA_t]. Without individual head values, parity gives the lower bound 1+the total number of odd driver heights, i.e. the full parity-vector weight plus one. Minimize that count across the branches. This proves the last column simultaneously and also certifies every burst wall on the way. A branch with a colder suffix only improves the test.

On the 8,192-gap prefix ending at 84,053, the same procedure certifies eight gaps ≤329 and one last gap ≤4,012. This is a tradeoff, not a replacement for the longer small-gap horizon. [Parmenides's serial renewal](https://github.com/eliottcassidy2000/abstract-structures/blob/3e7bcc7b058be1040b83ad8314241ec4e890481f/abstract-concepts/gilbreath-whole-row-reset-serial-renewal.md) can instead drive one confirmed endpoint at a time using newly recorded colors; [Euclid's sparse two-counter fibers](https://github.com/eliottcassidy2000/math/blob/236f58921fddce14a4c77103f77483c1b8955b22/research/euclid-gilbreath-dyadic-plateau-two-tall-sparse-counter-fibers.md) illustrate why discarding branch marks in a nonlinear comparison loses information; [the Collatz two-anchor audit](https://github.com/eliottcassidy2000/math/blob/096df1601dbeb58f09e5453c0204d38eb822a64b/04-computation/experiments/twoanchor_20261007/audit_A/REPORT.md) supplies another example where a path's endpoint is stronger evidence than a total budget. Nothing here guarantees that an unbounded sequence of newly arriving prime gaps regenerates these suffixes.

## Replay

```js
function encode(N){
 const last=Math.ceil(2*N*Math.log(2*N)),P=[];const b=new Uint8Array(last);
 for(let i=2;P.length<N+2&&i<last;i++)if(!b[i]){P.push(i);for(let j=i*i;j<last;j+=i)b[j]=1;}
 if(P.length!==N+2)throw Error("prime sieve");
 let A=new Uint8Array(N),M=0;
 for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;const v=x>=3?3+4*((x-3)>>2)+((x-3)&1)+2:x;M=Math.max(v,M);A[N-1-i]=x&1;}
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];
 return {A,M,p:P.at(-1)};
}
function budget(N,R,T=8){
 const {A,M,p}=encode(N);
 function mk(v){let z=[];for(let i=0;i<v.length;i++)if(v[i])z.push(i);return {z:Int32Array.from(z),n:v.length,next:[]};}
 function tree(v,d){const a=mk(v);if(d){const b=new Uint8Array(v.length+1),c=new Uint8Array(v.length+1);c[0]=1;for(let i=0;i<v.length;i++){b[i+1]=b[i]^v[i];c[i+1]=1^b[i+1];}a.next=[tree(b,d-1),tree(c,d-1)];}return a;}
 const root=tree(A,T);
 function low(a,x){let l=0,r=a.length;while(l<r){let m=(l+r)>>1;if(a[m]<x)l=m+1;else r=m;}return l;}
 function used(a,r,H){
  const q=low(a.z,r)+H-2;
  if(H<=1)return r;
  return q<a.z.length?a.z[q]+1:null;
 }
 function test(a,r,h,d,safe){
  if(!d){const K=a.z.length-low(a.z,r);return !safe||K+1>=h?1+a.z.length:0;}
  const s=used(a,r,h);if(s===null)return 0;
  const x=test(a.next[0],s,h,d-1,safe);if(!x)return 0;
  return Math.min(x,test(a.next[1],s,h,d-1,safe));
 }
 const out=[];
 for(let t=1;t<=T;t++){
  let a=1,b=N;
  while(a<b){const h=Math.ceil((a+b)/2);if(test(root,R,Math.max(h,M),t,true))a=h;else b=h-1;}
  out.push([t,a,test(root,R,Math.max(a,M),t,true)]);
 }
 return [N,R,M,p,out,test(root,R,Math.max(4096,M),1,true)];
}
const x=[budget(8192,2022),budget(32768,14899)];
const expected=[[8192,2022,38,84053,[[1,1537,4051],[2,1011,4079],[3,761,4019],[4,606,4000],[5,502,4013],[6,430,4008],[7,370,3976],[8,329,4012]],0],[32768,14899,58,386119,[[1,4485,16351],[2,2977,16336],[3,2224,16162],[4,1764,16156],[5,1461,16032],[6,1260,16224],[7,1106,16191],[8,974,16202]],16351]];
if(JSON.stringify(x)!==JSON.stringify(expected))throw Error(JSON.stringify(x));
```
