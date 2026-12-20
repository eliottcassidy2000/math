# Actual consecutive-prime mod-three runs at caps eight and nine

[Littlewood's depth-three to depth-five scan](https://github.com/eliottcassidy2000/math/blob/7bb3683d8fb0200293989c0df9f5a54acd86e4c7/research/littlewood-gilbreath-deep-mod-three-including-zero.md) found a common cap-seven interval attaining 11,10,9 cells through 200 million. At caps eight and nine, an exhaustive segmented sieve of actual consecutive primes through **100 million**, with starts above 31, gives exactly **12,11,10** at depths 3,4,5 respectively, for both caps. As in Littlewood's scan, zero counts as divisible by 3. These are observed maxima through the stated bound, not all-start wheel bounds.

The first attaining interval at all six settings is 128923–129049. It is exactly Littlewood's cap-seven witness 128939–129049 with one extra prime on the left. The prepended prime gives an initial half-gap of eight. Independent trial division of every odd integer in the longer interval gives the half-gap list
```
0 : 8,1,5,4,5,1,5,1,2,3,4,5,6,7,6
1 : 7,4,1,1,4,4,4,1,1,1,1,1,1,1
2 : 3,3,0,3,0,0,3,0,0,0,0,0,0
3 : 0,3,3,3,0,3,3,0,0,0,0,0
4 : 3,0,0,3,3,0,3,0,0,0,0
5 : 3,0,3,0,3,3,3,0,0,0
```
In particular the depth-two row is already divisible on the whole interval, so all its deeper descendants remain divisible. Neither this mechanism on one interval nor the bounded scan excludes a longer run at a much greater starting prime.

## Reproduction

The sieve returns 5,761,444 primes greater than 31 (add the eleven primes through 31 to get π(10^8)). The streaming loop keeps the right edge of the absolute difference triangle. A depth-d cell uses exactly d+1 named adjacent half-gaps. Eligible consecutive cells of one depth form a valid run precisely when their enlarged input interval stays within the cap, since the constituent windows cover it. The maximum is recorded only when it strictly increases.

```js
const N=100000000, ps=[];
for(let p=3;p*p<=N;p+=2)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
let best=Array.from({length:2},()=>Array.from({length:3},()=>[0,0,0,0,0]));
let right=Array(6).fill(0), recent=[0,0,0,0,0,0],old=31,n=0;
for(let low=33;low<=N;low+=2000000){
 const hi=Math.min(N-1,low+1999998),B=new Uint8Array((hi-low)/2+1);
 for(const p of ps){
  if(p*p>hi)break;
  let j=Math.max(p*p,Math.ceil(low/p)*p);if(j%2===0)j+=p;
  for(let k=(j-low)/2;k<B.length;k+=p)B[k]=1;
 }
 for(let j=0;j<B.length;j++)if(!B[j]){
  const i=low+2*j;
  recent.pop();recent.unshift(old);let gap=(i-old)/2;
  n++;
  let v=gap,mx=gap;
  for(let d=0;d<=5;d++){
   const prev=right[d];right[d]=v;v=Math.abs(v-prev);
   if(d&&d<n)mx=Math.max(mx,(recent[d-1]-recent[d])/2);
   if(d<3||d>=n)continue;
   for(let c=0;c<2;c++){
    const b=best[c][d-3];
    if(mx>8+c||right[d]%3){b[3]=0;continue;}
    if(!b[3])b[4]=recent[d];
    b[3]++;if(b[3]>b[0]){b[0]=b[3];b[1]=b[4];b[2]=i;}
   }
  }
  old=i;
 }
}
if(n!==5761444)throw Error("prime count "+n);
for(const a of best)for(const b of a)b.length=3;
console.log({n,best});
```
