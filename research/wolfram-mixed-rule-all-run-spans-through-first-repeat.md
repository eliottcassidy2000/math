# Every mixed-rule run count up through the first repeated endpoint residue

Use the [mixed linear Rule 90 / Rule 150 model](https://github.com/eliottcassidy2000/math/blob/b66b0316f538958a9565e76b9bd0511ca4f11802/research/wolfram-mixed-linear-rules-two-three-run-span-dyadic.md), with dyadic U<=T and endpoint polynomial Q=(1+X)P. The conditions are that 1+X^U and 1+X^T+X^(2T) divide Q. The first endpoint is zero and the last endpoint equals the output's inclusive span. The regime up through span 3T admits an exact classification for **every run count**, not just two and three.

## Spans strictly below 3T

For U<T, the possible run counts here are exactly r=3q with 1<=q<=T/2. Write q=Ua+b with 0<=b<U. The shortest span for r is

    2T+2q−1                      if b=0,
    2T+2q+U−b−1                   if b>0.

The number of minimizing translated-to-zero rows is respectively 1 or (2a+1)^(U−b). For U=T there is no nonzero row in this span range. In particular the three-run span in the earlier result is the q=1 case, including U=1.

Indeed no endpoint residue modulo 3T can repeat below 3T. For the quadratic factor, each residue modulo T must then be either absent or occupied by its complete triple {i,i+T,i+2T}. Thus there must be 2q triples for r=3q runs. Because U divides T and three is odd, the triple base offsets must occur with even counts in every class modulo U. For a base prefix of length L=2Ua+b' with 0<=b'<2U, the largest even-class selection has size 2Ua+2 max(0,b'−U): take each class's count rounded down to an even number. Inverting this gives the minimum L displayed above (span is 2T+L−1). The selected class containing zero has even capacity at the minimum and can include zero. When b>0 there are U−b odd classes of size 2a+1, each requiring deletion of exactly one element; this gives the multiplicity. For U=T no two triple bases share a residue.

## Exactly at the seam 3T

The outer endpoints {0,3T} use both copies of residue zero. The quadratic parity then excludes both T and 2T. All remaining endpoints are complete triples with bases in 1,...,T−1. Thus r=1+3q. For U<T, precisely 0<=q<=(T−2)/2 occur: the base residue classes have full even capacities except for residue zero, where excluding 0 leaves one odd count and costs one additional position. For U=T, only r=1 occurs. None of those run counts has a shorter span, by the strict-range result.

This concerns finite additive compositions and choices of seed. It neither sets a fixed-seed period nor supplies a relation among Rule 30's nonlinear sources.

## Replay
```js
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const pow=(a,b)=>a**b;
function even(mask,T,U){
 let v=0;for(let x=0;x<T;x++)if((mask>>x)&1)v^=1<<(x%U);
 return !v;
}
let checks=0, masks=0;
for(let T of [1,2,4,8,16])for(let U=1;U<=T;U*=2){
 const opt=new Map(),seam=new Set();
 for(let s=0;s<1<<T;s++){
  masks++;if(!even(s,T,U))continue;
  const w=pc(s);
  if(!(s&1))seam.add(1+3*w/2);
  if(s&1){
   const r=3*w/2,z=2*T+31-Math.clz32(s),old=opt.get(r);
   if(!old||z<old[0])opt.set(r,[z,1]);else if(z===old[0])old[1]++;
  }
 }
 for(let r=1;r<=3*T/2+1;r++){
  const q=r/3,a=Math.floor(q/U),b=q%U;
  const valid=U<T&&r%3===0&&q<=T/2;
  const v=valid?[2*T+2*q+(b?U-b:0)-1,b?pow(2*a+1,U-b):1]:null;
  if(JSON.stringify(opt.get(r)??null)!==JSON.stringify(v))throw [U,T,r,opt.get(r),v];
  const seamOK=r===1||(U<T&&r%3===1&&(r-1)/3<=(T-2)/2);
  if(seam.has(r)!==seamOK)throw ["seam",U,T,r];
  checks++;
 }
}
console.log({checks,masks});

```
