# First arithmetically perfect opposite-parity seam: exact bandwidth 446

This independently checks [the seminar's clipped A203069 seam census](https://github.com/eliottcassidy2000/abstract-structures/blob/a24e4450ab3e4b663bbf0c07126e709d960f00f6/matrix-tournament/a203069-optimal-seam-odd-composite-spectrum.md) and adds the bandwidth census at the first successful width, 512. A perfect mask here means all its **opposite-parity** edges have composite sum; its same-parity edges do not satisfy A203069. Bandwidth is in the sequence after deleting labels above q, not the original sequence or the natural label order.

At q=512 the exact bandwidths and odd shift sets are:

| Bandwidth | Four odd shifts |
|---:|---|
| 446 | 223, 253, 415, 445 |
| 494 | 415, 443, 463, 491 |
| 509 | 223, 253, 479, 509 |
| 509 | 415, 445, 479, 509 |
| 510 | 443, 445, 505, 511 |
| 510 | 463, 479, 495, 511 |
| 510 | 491, 495, 505, 509 |

To reconstruct the full seven nonzero shifts, append the differences (XORs) of the first listed shift with the other three. In particular the minimum cannot provide a local successor repair. This is exact for rank-three, parity-crossing XOR-coset masks only.

Run with Node. Unlike the submask replay, the arithmetic check below iterates literal repaired edges. Completeness follows because the odd shifts of any rank-three crossing subspace form a four-element affine plane, and any four distinct odd shifts with XOR zero form one. The last scan directly obtains the bandwidth of each whole subspace.

```js
function prime(s) {
  for(let p=2;p*p<=s;p++) if(s%p===0) return false;
  return s>1;
}
function clipped(q) {
  let v=1, used=new Set([1]), labels=[1];
  while(labels.length<q) {
    let x=(v&1)?2:1;
    while(used.has(x)||prime(v+x)) x+=2;
    used.add(x); v=x;
    if(x<=q) labels.push(x);
  }
  return Object.fromEntries(labels.map((x,i)=>[x-1,i]));
}
for(let n=3;n<=9;n++){
  const q=2**n, D=[], planes=[];
  for(let d=1;d<q;d+=2){
    let good=true;
    for(let x=0;x<q;x++){
      const y=x^d;
      if(x<y&&prime(x+y+2)){good=false;break;}
    }
    if(good) D.push(d);
  }
  for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++)
  for(let k=j+1;k<D.length;k++){
    const d=D[i]^D[j]^D[k];
    if(d>D[k]&&D.includes(d)) planes.push([D[i],D[j],D[k],d]);
  }
  console.log(q,D.length,planes.length);
  if(n!==9) continue;
  const pos=clipped(q);
  console.log(planes.map(P=>{
    const [a,b,c,d]=P;
    const shifts=[...P,a^b,a^c,a^d];
    let gap=0;
    for(const z of shifts) for(let x=0;x<q;x++)
      gap=Math.max(gap,Math.abs(pos[x]-pos[x^z]));
    return [gap,P];
  }).sort((x,y)=>x[0]-y[0]));
}
```
