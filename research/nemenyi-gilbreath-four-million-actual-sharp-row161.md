# Actual row 161 stays sharp through 4,194,304 prime half-gaps

Starting from prime 3, append the actual consecutive-prime half-gaps. The first binary absolute-difference row reaches depth 161 at append **1,094,424** and stays exactly there through **4,194,304**, whose last prime is **71,378,621**. In particular the actual sharp depth does not increase at this doubling. This uses actual raw magnitudes. The [two-million seven-prime online certificate](https://github.com/eliottcassidy2000/math/blob/a08f3af4afe7b9962241ff81e99804d6a96c2838/research/shannon-gilbreath-optimal-seven-test-online-first-gap-to-two-million.md) is a different statement, since it must control every tape compatible with the coarse data.

The direct replay tracks, on the actual tape, just the newest right diagonal through certified binary depth d. If the new rightmost cell at that depth is >1, extend the diagonal until it becomes binary. At depths beyond the previous d, the previous rightmost entry is exactly the Lucas-parity convolution of the earlier raw gap parities, because once a row is binary integer absolute difference agrees with XOR on it and every subsequent row. All other cells of the extended row belong to the previous prefix's binary tail. Thus the first depth accepted after an append is precisely the first binary row for that prefix, not merely a bound.

Using `fixture` from the pinned [online proof](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md), the complete actual-tape replay is:
```js
const N=4194304,{raw,P}=fixture(N);
if(raw.some((x,j)=>2*x!==P[j+2]-P[j+1]))throw Error("gap storage");
let a=new Uint8Array(512), b=a.slice(), d=0, jumps=[];
a[0]=raw[0];
for(let j=1;j<N;j++){
  b[0]=raw[j];
  let old=d;
  for(let r=1;r<=old;r++)b[r]=Math.abs(a[r-1]-b[r-1]);
  while(b[d]>1&&d<j){
    ++d;
    if(d>=a.length)throw Error("depth");
    let x=d-1,p=0;
    if(x<=old)p=a[x];
    else for(let h=x;;h=(h-1)&x){p^=raw[j-1-h]&1;if(!h)break;}
    b[d]=Math.abs(p-b[d-1]);
  }
  if(b[d]>1)throw Error("nonbinary apex");
  if(d!==old)jumps.push([j+1,d]);
  [a,b]=[b,a];
}
if(d!==161||P.at(-1)!==71378621||jumps.at(-1).join()!=="1094424,161")
  throw Error("audit");
```
