# Genuine alternating half-gap runs through one billion

This is a finite complement to the [19-wheel span bound](https://github.com/eliottcassidy2000/math/blob/1a4aa441968630e195d5992729a6fff09c4a849b/research/gilbreath-alternating-gap-bits-synchronizing-wheel-through-19.md), [23-wheel sharpening](https://github.com/eliottcassidy2000/math/blob/a7cd04c6ea0e5e9df79cbb755cae60e1b5a72306/research/hardy-gilbreath-alternating-half-gap-wheel-through-23-streaming.md), and [growing-wheel speed law](https://github.com/eliottcassidy2000/math/blob/d686a99094669466eafe37b95a6c6fb37913b52a/research/littlewood-gilbreath-growing-wheel-marked-poisson-clock.md). Here *every* endpoint is an actual prime and the points must be consecutive primes. On consecutive primes p_i>19 with last endpoint at most 10^9, mark each gap by ((p_(i+1)−p_i)/2) mod 2. The scan counts all alternating windows, including overlapping ones.

**Longest: 29 gaps, uniquely from 547,009,699 to 547,010,291, spanning 592.** There are exactly two 28-gap windows, both contained in that strip. The other record endpoints and even minima are supplied by the code. All 30 primes in the record strip, and the absence of other primes between them, were independently checked by trial division. The sieve returned 50,847,533 odd primes including those at most 19.

| Gaps | Window count | Minimum span | First prime attaining it |
|---:|---:|---:|---:|
| 2 | 25,876,965 | 6 | 37 |
| 4 | 6,762,541 | 12 | 97 |
| 6 | 1,755,642 | 26 | 266,663 |
| 8 | 457,069 | 36 | 2,674,513 |
| 10 | 118,787 | 54 | 244,778,099 |
| 12 | 30,928 | 72 | 244,778,081 |
| 14 | 8,029 | 98 | 677,162,561 |
| 16 | 2,115 | 136 | 192,113,473 |
| 18 | 566 | 166 | 192,113,473 |
| 20 | 162 | 216 | 192,113,423 |
| 22 | 42 | 262 | 911,301,271 |
| 24 | 11 | 356 | 131,334,977 |
| 26 | 5 | 434 | 499,151,573 |
| 28 | 2 | 580 | 547,009,699 |

None of the even windows reaches the mod-210 lower bound 14n−24 for 2n gaps. The large wheel slopes are long-run lower bounds with substantial additive constants, so these short-run data do not estimate their attainment or give a uniform prime-run limit.

## Replay

```js
const X=1000000000,N=1<<20,q=[];
for(let i=3;i*i<=X;i+=2)if(!q.some(p=>p*p<=i&&i%p===0))q.push(i);
let p=0,last=-1,run=0,count=0,record=[],min=[],num=[];
const ring=new Int32Array(128);
for(let a=3;a<=X;a+=2*N){
  const len=Math.min(N,Math.floor((X-a)/2)+1),s=new Uint8Array(len);
  for(const d of q){
    if(d*d>a+2*(len-1))break;
    let j=Math.max(d*d,Math.ceil(a/d)*d);if(j%2===0)j+=d;
    for(j=(j-a)/2;j<len;j+=d)s[j]=1;
  }
  for(let i=0;i<len;i++)if(!s[i]){
    const x=a+2*i;ring[count&127]=x;count++;
    if(p>19){
      const b=((x-p)/2)&1;run=b===last?1:run+1;last=b;
      if(run>=128)throw Error("increase ring");
      if(run>record.length)record.push([ring[(count-1-run)&127],x]);
      for(let n=2;n<=run;n+=2){
        let j=n/2;num[j]=(num[j]||0)+1;
        const y=ring[(count-1-n)&127];
        if(!min[j]||x-y<min[j][0])min[j]=[x-y,y,x];
      }
    }
    p=x;
  }
}
console.log({count,record,min,num});
```
