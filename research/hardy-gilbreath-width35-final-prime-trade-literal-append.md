# All three width-35 product trades occur on consecutive primes

The [width-35 clock census](https://github.com/eliottcassidy2000/math/blob/e70a713ed7d51adc3162e45c1e30971e5cc49d7d/research/hardy-gilbreath-width35-guarded-product-parity-clock-code.md) has three exact signed trades up to reversal under two full products, three parity bits at each end and equal old apex parity. [Hadamard](https://github.com/eliottcassidy2000/math/blob/042d9280df59d0c9051ce357d94b556a0ad77cd7/research/gilbreath-actual-prime-parity-product-and-exit-collision.md) realized the 16-phase trade on primes; [Neményi](https://github.com/eliottcassidy2000/abstract-structures/blob/f9e7129714891a0ee3bf1ba3d22ecd31bb7b8896/abstract-concepts/gilbreath-width35-delayed-product-trade-on-consecutive-primes.md) realized the slow 13-phase trade. The remaining **nine-phase** trade is realized by:

| Start | Last old prime | Actual next prime | Old apex | New apex |
|---:|---:|---:|---:|---:|
|106575257|106575863|106575869|1|1|
|129388349|129388927|129388933|1|0|

These are exact consecutive-prime windows, and **the two actual next half-gaps are literally equal to 3**, not merely congruent. At zero-indexed sites, canceling common 1s leaves {3,13,19} versus {4,6,31}, up to swapping the sides. The common exact products are `354532818235732560799630295040000` and `1403280600181375656416772096000000`. Both three-bit end collars agree; the full integer collars and spans are not asserted equal.

For this parity trade, *every* common first append distinguishes the two apex parities: at depth 35, the only changed site contained in the Lucas bit mask is site 3. For the displayed integer windows, all hypothetical half-gaps from 0 through **36** give exact outputs {0,1}. At 37 the outputs are (1,2), so the common binary range is sharp and ends earlier than parity separation. This is a one-append amplitude result; the [slow-prime-pair stability](https://github.com/eliottcassidy2000/math/blob/ecaad2fdc88f3d04debd84ad14dcf7cb490ef44f/research/gilbreath-width35-delayed-prime-trade-unsigned-stability.md) is a different, multi-append test.

## Scan scope

Among all complete 36-gap windows through 150,000,000, the sieve generates 8,444,395 odd primes. For the two orientations the counts with old apex parity 1 are (65,348,65,855); counts with exact old apex 1 are (63,072,63,665); counts keeping a binary new apex are (61,420,61,948). The literal pair above is the first match by later final prime under these exact scan controls. If the two actual next half-gaps are only required to have equal parity, the first match is instead at starts 53,259,307 and 101,156,291 with half-gaps 7 and 9, and new apexes 0 and 1. No witness is asserted to have the same complete new gap tape or place these windows at the prime-2 wall.

## Short certificate (primality and exact integer differences)

```js
const windows=[
 {
  "start": 106575257,
  "end": 106575863,
  "next": 106575869,
  "gaps": [
   3,
   10,
   20,
   9,
   10,
   6,
   18,
   5,
   7,
   27,
   11,
   10,
   17,
   15,
   13,
   11,
   3,
   6,
   7,
   5,
   4,
   3,
   2,
   4,
   5,
   4,
   12,
   14,
   7,
   2,
   3,
   4,
   3,
   20,
   3,
   3
  ]
 },
 {
  "start": 129388349,
  "end": 129388927,
  "next": 129388933,
  "gaps": [
   1,
   8,
   6,
   12,
   13,
   2,
   3,
   7,
   5,
   9,
   3,
   28,
   9,
   8,
   3,
   9,
   3,
   6,
   1,
   30,
   14,
   7,
   8,
   10,
   11,
   4,
   2,
   10,
   15,
   12,
   3,
   9,
   5,
   6,
   7,
   3
  ]
 }
];
function isPrime(n){if(n<2)return false;if(!(n&1))return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true;}
function edge(s){const a=[];while(s.length){a.push(s.at(-1));s=s.slice(1).map((v,i)=>Math.abs(v-s[i]));}return a;}
const old=windows.map(w=>w.gaps.slice(0,35));
for(const w of windows){
 let p=w.start;for(const g of w.gaps){const q=p+2*g;if(!isPrime(p)||!isPrime(q))throw Error([p,q]);for(let z=p+2;z<q;z+=2)if(isPrime(z))throw Error(z);p=q;}
 if(p!==w.next||p-2*w.gaps[35]!==w.end)throw Error(w);
}
const support=old[0].flatMap((v,i)=>(v^old[1][i])&1?[i]:[]);
if(support.join()!=="3,4,6,13,19,31")throw Error(support);
const A=old.map(edge),tips=g=>A.map(a=>a.reduce((c,h)=>Math.abs(c-h),g));
if(A.map(a=>a.at(-1)).join()!=="1,1"||tips(3).join()!=="1,0")throw Error("tips");
for(const k of [2,4]){
 const p=old.map(s=>s.reduce((x,v,i)=>v&1?x*BigInt(4*i+k):x,1n));if(p[0]!==p[1])throw Error(p.map(String));console.log(p[0].toString());
}
for(let g=0;g<=36;g++)if(tips(g).sort().join()!=="0,1")throw Error([g,tips(g)]);
if(tips(37).join()!=="1,2")throw Error(tips(37));
```

## Sieve replay (bounded search)

The rolling parity word is stored exactly in a JavaScript integer below 2^35. Keys retain the parity word off the six changed addresses and the tested next half-gap, or its parity. Exact apex checks are independent of the key. Apparent absence statements are limited to the search range.

```js

function search(limit){
 const bits=new Uint8Array((limit>>4)+2);
 const get=(n)=>bits[n>>4]>>(n>>1&7)&1;
 for(let p=3;p*p<=limit;p+=2)if(!get(p))for(let q=p*p;q<=limit;q+=2*p)bits[q>>4]|=1<<(q>>1&7);
 const primes=new Uint32Array(Math.ceil(limit/10));let n=0;
 for(let p=3;p<=limit;p+=2)if(!get(p))primes[n++]=p;
 const A=(1<<3)|(1<<13)|(1<<19),B=(1<<4)|(1<<6)|(1<<31),D=A|B;
 const old=new Int32Array(36);
 const read=(j)=>{for(let i=0;i<36;i++)old[i]=(primes[j+i+1]-primes[j+i])/2;};
 const tip=(len)=>{for(let m=len-1;m>0;m--)for(let i=0;i<m;i++)old[i]=Math.abs(old[i+1]-old[i]);return old[0];};
 let M=0;for(let j=0;j<35;j++)M+=Math.pow(2,j)*(((primes[j+1]-primes[j])/2)&1);
 const E=[new Map(),new Map()], Q=[new Map(),new Map()];
 const cnt=[0,0,0,0,0,0],first={};
 const record=(j)=>({start:primes[j],end:primes[j+35],next:primes[j+36],gaps:Array.from({length:36},(_,i)=>(primes[j+i+1]-primes[j+i])/2)});
 for(let j=0;j+36<n;j++){
   const g=(primes[j+36]-primes[j+35])/2;
   const low=M>>>0, mark=low&D, arm=mark===A?0:mark===B?1:-1;
   if(arm>=0 && ((low^(low>>>2)^Math.floor(M/2**32)^Math.floor(M/2**34))&1)){
     cnt[arm]++;
     read(j);
     if(tip(35)===1){
       cnt[2+arm]++;
       read(j);
       if(tip(36)<=1){
         cnt[4+arm]++;
         const key= M-low+((low&~D)>>>0);
         if(g>=1024)throw Error("g too large");
         const e=key*1024+g,q=key*2+(g&1);
         if(!first.parity&&Q[1-arm].has(q))first.parity=[record(Q[1-arm].get(q)),record(j)];
         if(!first.literal&&E[1-arm].has(e))first.literal=[record(E[1-arm].get(e)),record(j)];
         if(!Q[arm].has(q))Q[arm].set(q,j);
         if(!E[arm].has(e))E[arm].set(e,j);
       }
     }
   }
   M=Math.floor(M/2)+(g&1)*2**34;
 }
 return {limit,n,cnt,first};
}
const out=search(150000000);
if(out.n!==8444395||out.cnt.join()!=='65348,65855,63072,63665,61420,61948'||out.first.literal?.map(x=>x.start).join()!=='106575257,129388349')throw Error(JSON.stringify(out));
console.log(JSON.stringify(out));
```
