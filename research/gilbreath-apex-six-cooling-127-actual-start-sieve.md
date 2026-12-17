# The unique 127-cooling apex-six word cannot start through 10^17

The [marked wall census](https://github.com/eliottcassidy2000/math/blob/fd76b9185a20d50e7763c00d256549a4f6bddd3b/research/gilbreath-unrestricted-apex-six-wall-cooling-127.md) finds one oriented 34-gap winner at apex six with one physical gap 18. Its half-gap word is
```
1878787872787816876545678787878918
```
and its diameter is 438. The word is admissible, but **no 35 primes**, consecutive or otherwise, realize those exact offsets with positive starting prime at most 10^17. In the cap-16/one-18 model with apex six, this excludes the best cooling interval through 127 on actual primes in that height range; it does not exclude every apex-six cone. You cannot conclude the runner-up is realized. Reversal has the same admissibility but is not the same marked cooling report; this sieve concerns the displayed orientation.

The only necessary small-start fact about the progression bank is that no address through the 41# wheel is at most 433, which the replay certifies. Starts ≤433 are tested directly because a marked site equal to a sieving prime need not be composite. Through 41 the wheel has exactly 239,904 classes; including prime 43 gives exactly 29,340,127 starts ≤10^17. Every one has a shifted endpoint divisible by a prime at most 433. The largest required divisor occurs, for example, at start 47,697,835,463,995,901 in the increasing divisor order.

## Exact replay
```js
const w="1878787872787816876545678787878918";
const u=[0];for(const g of w)u.push(u.at(-1)+2*+g);
const P=[];for(let p=2;p<1000;p++)if(P.every(q=>p%q))P.push(p);
const prime=x=>x>=2&&P.every(q=>q*q>x||x%q||q===x);
for(const a of P.filter(p=>p<=433))if(u.every(v=>prime(a+v)))throw Error("small start");
function mask(p){const z=new Uint8Array(p).fill(1);for(const v of u)z[(p-v%p)%p]=0;return z;}
let M=1,C=[0];
for(const p of P.filter(p=>p<=41)){
 const U=mask(p),B=[];
 for(const a of C)for(let t=0;t<p;t++){
  const b=a+t*M;if(U[b%p])B.push(b);
 }
 C=B;M*=p;
}
if(M!==304250263527210||C.length!==239904||C.some(a=>a<=433))throw Error("CRT");
const Q=P.filter(p=>p>=43&&p<=433).map(p=>[p,M%p,mask(p)]);
const X=10n**17n,m=BigInt(M);
let count=0,maxKill=0;
for(const a of C){
 const top=Number((X-BigInt(a))/m);
 const A=Q.map(([p])=>a%p);
 for(let v=0;v<43&&v<=top;v++)if(Q[0][2][(A[0]+v*Q[0][1])%43]){
  for(let j=v;j<=top;j+=43){
   count++;let stop=0;
   for(let i=1;i<Q.length;i++){
    const [p,t,U]=Q[i];if(!U[(A[i]+t*j)%p]){stop=p;break;}
   }
   if(!stop)throw Error("surviving start "+(BigInt(a)+BigInt(j)*m));
   maxKill=Math.max(maxKill,stop);
  }
 }
}
if(count!==29340127||maxKill!==433)throw Error("sieve totals");
```
The start (a+jM) never goes through an inexact floating representation. Only the small quotient bound and its residue products do. Wheel masks are formed from all 35 offsets, not independent gap windows. Composite guards in the intervening spaces are unnecessary for this exclusion, since at least one required prime already fails.
