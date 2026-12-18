# The four-symbol six-chunk selector has an exact coverage–veto frontier

Start from [the six-chunk live-carry bank](https://github.com/eliottcassidy2000/abstract-structures/blob/e342abb11a2535a8e57becd9a2a63fe59ffa194b/abstract-concepts/gilbreath-cap42-six-chunk-live-carry-full-selector.md), but allow **every fixed odd low chunk**, and every compatible upper inventory. Keep the second chunk in {0,16,32,48}, the top chunk at least 16, and the cap-42 forward pair at spacing 150. The exact results in the target mod-21 class 8 are:

| Coverage required before the extra sieve | Number of (low chunk, inventory) selectors | Largest first veto prime among their words |
|---|---:|---:|
| all 195 coset addresses | 6 | 53 |
| all 9 original-wheel addresses | 492 | 313 |

The six full-address selectors have low chunks 13, 39, 29, 27, 55, 23 and respective cutoffs 53, 53, 47, 43, 41, 31 in this order. Thus changing the low chunk does not improve 53 if full address coverage is required in this four-symbol branch. The best nine-address selector uses low chunk 23 and upper inventory key 19864510149700. It covers 176 of the 195 addresses in 6,558 words. Its unique last survivor is **61,708,118,039**, which passes every smaller prime and has a marked composite at offset 42 divisible by 313. The best eligible selector with low chunk fixed at 13 instead reaches 79; there are ten such low-13 selectors covering all nine.

These are counts of ordered choices of low chunk plus a joint base-4/base-8 inventory for the five upper chunks. They are not counts of globally unique 32-histogram profiles if two branches share a profile. Coverage is measured **before** any extra primes are applied. This is distinct from [the unrestricted six-chunk global prime-wheel frontier](https://github.com/eliottcassidy2000/math/blob/339e65b7dff15eba9403de2c6fa6141b62450f0c/research/hardy-gilbreath-six-chunk-global-prime-wheel-frontier.md), which asks how many addresses remain covered **after** a new wheel prime is applied, and from [the unrestricted prime scan](https://github.com/eliottcassidy2000/math/blob/b0918e33b10f18bc0ebde9056340327b13f8acfb/research/weil-gilbreath-cap42-spacing150-unrestricted-scan-1e13.md).

## Why the count is exhaustive in this branch

For a fixed low chunk ℓ and marked shift h, its low output is (ℓ+h) mod 64 and its carry c is at most five. Adding c to any a∈{0,16,32,48} changes the base-4 and base-8 inventories by the same vector: the upper base-4 digit a/16 stays put, and the lower base-8 digit changes from 0 to c. There is no overflow. Because the leading chunk is at least 16, none of the padded leading digits disappear in either base. Thus the common histogram condition for fixed ℓ is exactly a common inventory on the upper five chunks, including a. The radix-packed key below is collision free: each of its base-16 counts is at most 15.

Enumerate the upper words once. There are 4·48·64³=50,331,648, grouped into 169,027 inventories. Each inventory fixes the sum of its five numbers mod 21: the base-4 histogram fixes mod 3 and base-8 fixes mod 7. Because 64≡1 mod21, its residue set lies in one class, and because 64 is its own inverse mod4095, the low-chunk translations can be evaluated without re-enumerating upper words. Then sieve every word in every qualifying selector. Every word is odd and exceeds every tested prime, so divisibility is a genuine composite veto. This does not resolve primality of the spacing-150 shape or the infinite Gilbreath wall.

## Exact JavaScript replay

```js

const H=[0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294], G=[0,16,32,48];
const W=Array.from({length:64},(_,x)=>16**(x&3)+16**((x>>2)&3)+16**((x>>4)&3)+16**(4+(x&7))+16**(4+(x>>3)));
const elig=Array.from({length:195},(_,i)=>8+21*i).filter(x=>H.every(h=>[3,5,7,13].every(p=>(x+h)%p!==0)));
const m=(x,q)=>(x%q+q)%q, map=new Map(); let multisets=0,words=0;
function scan(action,filter){
 const A=new Uint8Array(4);
 for(const a of G)for(let i=0;i<64;i++)for(let j=i;j<64;j++)for(let k=j;k<64;k++)for(let l=Math.max(k,16);l<64;l++){
   const key=W[a]+W[i]+W[j]+W[k]+W[l], cls=(a+i+j+k+l)%21;
   const rec=filter(key,cls);if(!rec)continue; A[0]=i;A[1]=j;A[2]=k;A[3]=l;
   function recu(mask,depth,val){if(depth===4){action(rec,val*64+a);return;}let old=-1;for(let t=0;t<4;t++){const b=A[t];if((mask>>t)&1||b===old||(!depth&&b<16))continue;old=b;recu(mask|1<<t,depth+1,64*val+b);}}
   recu(0,0,0);
 }}
scan((r,u)=>{const z=(u%4095-r.cls)/21; const slot=z>>5,bit=1<<(z&31);if(!(r.mask[slot]&bit)){r.mask[slot]|=bit;r.n++;}r.total++;words++;}, (key,cls)=>{multisets++;let r=map.get(key);if(!r){r={key,cls,mask:new Uint32Array(7),n:0,total:0,low:[]};map.set(key,r);}if(r.cls!==cls)throw Error("key");return r;});
let all=[],nine=[];const target=new Map();
for(const [key,r] of map)for(let low=1;low<64;low+=2)if((low+r.cls)%21===8){
 const good=elig.every(x=>{const u=m(64*(x-low),4095),z=(u-r.cls)/21;return (r.mask[z>>5]>>>(z&31))&1;});
 if(good){const t={key,low,cov:r.n,total:r.total,cap:0,n:[],late:0};nine.push(t);if(r.n===195)all.push(t);target.set(key,[...target.get(key)??[],t]);}
}
const primes=[];for(let p=3;p<=313;p+=2)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
const bad=primes.map(p=>p<300?new Set(H.map(h=>(p-h%p)%p)):null);
function fail(n){for(let j=0;j<primes.length;j++){const p=primes[j],x=n%p;if(bad[j]?bad[j].has(x):H.some(h=>(x+h)%p===0))return p;}return Infinity;}
scan((rr,u)=>{for(const r of rr){const n=64*u+r.low,p=fail(n);if(p>r.cap){r.cap=p;r.n=[n];}else if(p===r.cap)r.n.push(n);}},key=>target.get(key));
const order=(a,b)=>b.cap-a.cap||b.cov-a.cov;
const out={classes:map.size,multisets,words,all:all.sort(order),nine:nine.length,topNine:nine.sort(order).slice(0,10)};
if(out.classes!==169027||words!==50331648||out.nine!==492||all.length!==6||all[0].cap!==53||out.topNine[0].cap!==313||out.topNine[0].n.join()!=="61708118039"||nine.some(x=>!Number.isFinite(x.cap)))throw Error(JSON.stringify(out));
console.log(JSON.stringify(out,null,2));
```
