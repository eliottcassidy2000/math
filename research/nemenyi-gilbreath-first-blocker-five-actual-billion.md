
# Actual first-blocker-5 runs through one billion

**Finite exact.** This is the other half of the [first-blocker-at-least-7 census](https://github.com/eliottcassidy2000/math/blob/f67491a92e542e3054cea8ea6cb91cc2459c8514/research/hardy-gilbreath-five-unit-actual-runs-through-billion.md). The scan includes all consecutive odd-prime windows ending at or below 1,000,000,000, with prime parameters 11 ≤ q < 2048, q≡1 mod 3 and 5 not dividing q+8. Cap half-gaps at q+5, and count runs of positive multiples of q in the second normalized absolute-difference row. The largest observed run has **five outputs**, at q=13. Its all-height upper bound is [13 outputs](https://github.com/eliottcassidy2000/math/blob/2b2f13385f5985dd4532395fd3a423e7f5a04227/research/nemenyi-gilbreath-five-unit-first-blocker-five-complete.md), not five.

| q | Maximum outputs | Number of windows attaining that maximum | First start and end |
|---:|---:|---:|---|
| 13 | 5 | 4 | 132545977–132546133 |
| 19 | 4 | 10 | 280808183–280808309 |
| 31 | 4 | 2 | 519178183–519178357 |
| 43 | 2 | 8 | 325541467–325541659 |
| 61 | 1 | 683 | 1357183–1357333 |
| 73 | 1 | 149 | 4652353–4652521 |
| 79 | 1 | 86 | 37305713–37305889 |
| 103 | 1 | 5 | 548779417–548779633 |
| 109 | 1 | 1 | 844848463–844848691 |

All remaining parameters in the named range have zero qualifying outputs. The five-output witness has the consecutive-prime list
```
132545977, 132545983, 132546017, 132546053,
132546061, 132546067, 132546101, 132546133
```
and half-gaps (3,17,18,4,3,17,16), giving second row (13,13,13,13,13). Trial division of every integer in the span independently confirms both primality of the eight named entries and absence of an intervening prime. The four-output examples at 19 and 31 were checked independently in the same way. At q=13 the seven-gap witness is part of the long-wheel template read in reverse, with the suffix 16 marking entry to the reversed collar; it is not an extremal full admissible word. This gives an actual adjacency witness to contrast the [q=727 skipped-prime case](https://github.com/eliottcassidy2000/math/blob/aceda00f67c7b3e632c0160a7826f6ce93c6dfd9/research/cauchy-gilbreath-727-admissible-tuple-skipped-prime-gap-catalogue.md).

## Reproduction

The odd segmented sieve emits 50,847,534 primes including 2. Windows use only odd primes. The last three half-gaps determine one output; under the cap it is at most q+4<2q, so a positive multiple can only be q itself. Check the cap on each output's three raw half-gaps; concatenation gives the cap over the full window. The maximum count at fixed q counts endings of maximum-length windows.

```js
function scan(N, Q=2048){
 const R=Math.floor(Math.sqrt(N)), small=new Uint8Array(R+1),P=[];
 for(let p=2;p<=R;p++)if(!small[p]){P.push(p);if(p*p<=R)for(let m=p*p;m<=R;m+=p)small[m]=1;}
 const wanted=new Uint8Array(Q);
 for(const q of P)if(q<Q&&q>=11&&q%3===1&&(q+8)%5!==0)wanted[q]=1;
 const W=Object.create(null), A=new Uint8Array(1<<19);
 let last=0,g0=0,g1=0,prev=0,len=0,start=0,primeCount=1;
 for(let lo=3;lo<=N;lo+=2*A.length){
  const B=Math.min(A.length,1+Math.floor((N-lo)/2)),hi=lo+2*(B-1);
  A.fill(0,0,B);
  for(let i=1;i<P.length;i++){let p=P[i];if(p*p>hi)break;let s=Math.max(p*p,Math.ceil(lo/p)*p);if(!(s&1))s+=p;
   for(let j=(s-lo)>>1;j<B;j+=p)A[j]=1;}
  for(let j=0;j<B;j++)if(!A[j]){
   let x=lo+2*j;primeCount++;
   const a=(x-last)/2;
   const q=Math.abs(Math.abs(a-g1)-Math.abs(g1-g0));
   if(wanted[q]&&Math.max(a,g1,g0)<=q+5&&g0>0&&g1>0&&last>0){
    if(prev===q)len++;else{len=1;start=last-2*(g0+g1);}
    if(!W[q]||W[q].len<len)W[q]={len,count:1,start,end:x};else if(W[q].len===len)W[q].count++;
    prev=q;
   }else{prev=0;len=0;}
   if(last){g0=g1;g1=a;}
   last=x;
  }
 }return {primeCount,found:W};
}

const got=scan(1000000000);
const want={"primeCount":50847534,"found":{"13":{"len":5,"count":4,"start":132545977,"end":132546133},"19":{"len":4,"count":10,"start":280808183,"end":280808309},"31":{"len":4,"count":2,"start":519178183,"end":519178357},"43":{"len":2,"count":8,"start":325541467,"end":325541659},"61":{"len":1,"count":683,"start":1357183,"end":1357333},"73":{"len":1,"count":149,"start":4652353,"end":4652521},"79":{"len":1,"count":86,"start":37305713,"end":37305889},"103":{"len":1,"count":5,"start":548779417,"end":548779633},"109":{"len":1,"count":1,"start":844848463,"end":844848691}}};
if(JSON.stringify(got)!==JSON.stringify(want))throw Error('scan mismatch');
console.log(got);
```
