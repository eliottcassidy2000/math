# Genuine folds on the prime-2 wall: exact budget and a million-range census

The [nonfolding-tail obstruction](https://github.com/eliottcassidy2000/math/blob/6dea7073b3440be3cb80951a8679c299567650e6/research/gilbreath-binary-nonfolding-tail-cannot-be-consecutive-primes.md) says an eventually nonfolding binary continuation cannot be the consecutive primes. Here is an exact accounting rule and its anchored finite replay. A **genuine fold** means strictly negative unreflected input, not a tie.

Let b_i be the old right edge from top to apex. Append half-gap h, set c_0=h, and write r_i=(b_i−c_i)_+ and c_(i+1)=|c_i−b_i|. Put S=Σ b_i. Telescoping c_(i+1)=c_i−b_i+2r_i gives
`
Σ r_i = (S−h+c_apex)/2.
`
In particular a cold append to a cap-H edge needs at least ceil((S−h+c_apex)/(2H)) genuine folds when H>0. A binary suffix gives a sharper count: if it has W ones and receives value C, it contributes exactly ceil(max(0,W−C)/2) genuine folds, all of overshoot one. The first C ones subtract to zero; the rest toggle, with a fold at every other one starting with the first remaining one. Zeroes do nothing. The initial bound C≤max(h,H) follows from |x−b|≤max(x,b). Thus any large old pulse reserve rules out *sparse* folding as well as completely nonfolding appends under a bounded gap. No reserve lower bound on all consecutive primes is assumed.

## Packed exact replay

Keep the nonbinary prefix of the edge as integers and the rest packed into 32-bit words. Once the incoming value is binary, its outputs are the incoming bit XOR the exclusive prefix parity of each packed word. The five shifts produce that parity; the word popcount gives its genuine folds without counting ties. The integer telescoping identity is independently checked at each append. A separate scalar scan through 300,000 matched the nonfolding list, the peak fold count (6,573), the recorded late minima in that range, and the overshoot checksum (84,818,322).

Through the last prime below one million, 999,983, **the only three entirely nonfolding appends are 3→5, 5→7, and 7→11**. All 78,493 subsequent appends fold. For landing primes at least 300,000 the lowest fold count is 6,415 (at 300,799); from 750,000 it is 14,924 (at 750,097). The landing at 999,983 has 19,672 genuine folds, totaling 19,687 overshoot units. These count folds across each new anchored right edge, not successive hot cells on the apex. The finite result neither certifies indefinite replenishment nor proves Gilbreath.

```js
const run=(X)=>{
 const primes=new Uint8Array(X+1).fill(1);primes[0]=primes[1]=0;
 for(let p=2;p*p<=X;p++)if(primes[p])for(let j=p*p;j<=X;j+=p)primes[j]=0;
 const ps=[];for(let p=3;p<=X;p+=2)if(primes[p])ps.push(p);
 const bits=new Uint32Array(Math.ceil(ps.length/32)),raw=new Uint16Array(ps.length);
 const put=(i,c)=>{const j=i>>>5,m=1<<(i&31);bits[j]=(bits[j]&~m)|((c&1)<<(i&31));raw[i]=c;};
 function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
 let cut=-1,S=0,max=0,checksum=0,total=0,non=[],records=[],minima=[Infinity,Infinity,Infinity,Infinity],bands=[10000,100000,300000,750000];
 for(let k=1;k<ps.length;k++){
  let m=k-1,h=(ps[k]-ps[k-1])/2,c=h,next=0,newCut=-1,F=0,R=0,i=0;
  if(h>65535)throw Error('edge storage cap');
  for(;i<m&&(i<=cut||c>1);i++){
   const b=i<=cut?raw[i]:(bits[i>>>5]>>>(i&31))&1;
   if(c>1)newCut=i;
   put(i,c);next+=c;let z=b-c;if(z>0){R+=z;F++;}c=Math.abs(z);
  }
  while(i<m){
   const j=i>>>5,off=i&31,len=Math.min(32-off,m-i),mask=len===32?0xffffffff:(1<<len)-1;
   let q=(bits[j]>>>off)&mask,w=pop(q),f=(w+1-c)>>1;
   F+=f;R+=f;
   q^=q<<1;q^=q<<2;q^=q<<4;q^=q<<8;q^=q<<16;
   const out=((q<<1)^(-c))&mask;
   c^=w&1;next+=pop(out);
   bits[j]=(bits[j]&~(mask<<off))|(out<<off);i+=len;
  }
  put(m,c);next+=c;if(c>1)newCut=m;
  if(c>1||c!==h-S+2*R)throw Error("wall/ledger "+[ps[k],c,h,S,R]);
  if(!F)non.push([ps[k-1],ps[k],h,S,c]);
  for(let j=0;j<bands.length;j++)if(ps[k]>=bands[j]&&F<minima[j]){
   minima[j]=F;records[j]=[ps[k],h,S,F,R,newCut];
  }
  max=Math.max(max,F);checksum=(checksum+R)%1000000007;total+=F;
  if(k===ps.length-1)records.push([ps[k],h,S,F,R,newCut]);
  S=next;cut=newCut;
 }
 return {count:ps.length,non,records,max,checksum,total};};
const z=run(1000000);
if(JSON.stringify(z.non)!=="[[3,5,1,0,1],[5,7,1,1,0],[7,11,2,1,1]]"||
   z.count!==78497||z.max!==19813||z.checksum!==771464790||z.total!==770355934||
   z.records[2][3]!==6415||z.records[3][3]!==14924||z.records[4][3]!==19672)throw Error(JSON.stringify(z));
console.log(z);
```
