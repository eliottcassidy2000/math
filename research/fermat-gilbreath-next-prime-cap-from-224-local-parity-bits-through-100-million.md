# The genuine next-prime reset cap needs only 224 shallow parity bits through 100 million

In the [anchored complete-reset criterion](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md), distinguish the two obligations: (i) completeness of the suffix of integer drivers, and (ii) the actual next prime q lies below the total cap S+1. **The second alone can be certified from shallow binary data.** Through the last prime below 100,000,000, every actual append passes this stronger cap test, with no exact difference height read. At each prefix it needs at most **224** low-depth right-edge bits; this number is optimal for this specific initial-segment certificate through that cutoff. This does not check the full reset criterion to 100 million or prove Gilbreath's conjecture.

## The certificate

Let c₀,…,cₙ be the right edge of the actual prefix ending at pₙ. At positive depths i<n the cells cᵢ are even, because they are in the odd-prime part. The last cₙ is odd, whether or not it equals 1: the left-wall parity is forced by induction against its even neighbor. Set bᵢ=(cᵢ/2) mod 2 for 1≤i<n. For any prefix of these bits of length R, with K_R ones,
```text
S+1−pₙ ≥ 2+2 K_R.
```
Thus the actual gap g=q−pₙ passes the endpoint cap whenever K_R≥(g−2)/2. This implication needs no assumption on any earlier **integer** wall heights, and has no converse. It is also a cap check only; below the cap there can still be holes if the integer suffix fails.

The bits evolve compatibly under clipping. When a new gap g is appended, the first new bit is g/2 mod 2. After that, each new bit is the XOR of the preceding new bit and the preceding old bit. In packed notation this is prefix-XOR of the old bit column shifted left by one, with the new gap bit at the bottom. Within a 32-bit word five doubling shifts give prefix-XOR. Only the high bit of the preceding prefix word needs to cross a word boundary. No deep part of the triangle is computed or approximated. The prime p₁=3 to p₂=5 step uses zero available bits and passes the cap.

## Exact finite extreme

The worst certificate is the actual gap **220**, from **47,326,693** to **47,326,913**. Among the first 223 bits there are 108 ones, and among the first 224 there are 109. Consequently the prefix of length 223 would prove only a 218-unit cap at that step; length 224 proves 220. Independent trial division on the surrounding primes and direct Lucas sums on the reversed half-gap residues reproduce both counts. All 5,761,453 eligible appends from the prefix ending at 3 through q=99,999,989 passed. The computation keeps at most 512 low bits and records the *earliest* position of the required rank; the maximum is 224. A fixed R cannot work globally because prime gaps are unbounded and this lower cap is at most 2+2R. The meaningful all-height question is whether the needed rank is reached in an appropriately growing shallow prefix, not whether 224 is universal.

## Exact replay

```js
function clipped(N,R){
const C=new Uint8Array((N+1)>>>1);
for(let p=3;p*p<=N;p+=2)if(!C[p>>>1])for(let q=p*p;q<=N;q+=2*p)C[q>>>1]=1;
const U=new Uint32Array(R>>>5);
function wt(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
let n=1,p=3,last=0,count=0,min=[Infinity],deep=[0],fail=0,largest=[0];const examples=[];
for(let q=5;q<=N;q+=2)if(!C[q>>>1]){
 const gap=q-p, want=(gap-2)>>>1, margin=2+2*count-gap;
 if(gap>largest[0])largest=[gap,p,q];
 if(margin<0){fail++;if(examples.length<30)examples.push([p,q,count,margin]);}
 if(n>=1024&&margin<min[0])min=[margin,n,p,q,count];
 if(want&&count>=want){let c=0,k=0;
  while(c+wt(U[k])<want){c+=wt(U[k]);k++;}
  let x=U[k];for(let j=1;j<want-c;j++)x&=x-1;
  const need=32*k+(32-Math.clz32(x&-x));
  if(need>deep[0])deep=[need,n,p,q,gap,count];
 }
 n++;let s=(gap>>>1)&1,f=0;count=0;
 const nodes=Math.min(R,n-1), W=(nodes+31)>>>5;
 for(let j=0;j<W;j++){
  const a=U[j];let x=(a<<1)|s;s=a>>>31;
  x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;x^=-f;f=x>>>31;
  if(j===W-1&&nodes%32)x&=(2**(nodes%32)-1);
  U[j]=x;count+=wt(x);
 }
 last=q;p=q;
 
}
return {last,depth:n,fail,examples,min,deep,largest};
}
const z=clipped(100000000,512);
if (z.fail || z.last!==99999989 || z.depth!==5761454 || String(z.deep)!=="224,2850173,47326693,47326913,220,261") throw Error(JSON.stringify(z));
```
The [independent exact integer suffix audit through 1,999,993](https://github.com/eliottcassidy2000/math/blob/85ced30a1e361b5927bc18aa76ae541a4c446c71/research/gilbreath-terminal-reset-short-suffix-audit-through-two-million.md) tests both obligations; the bigger bound here applies only to the endpoint inequality.