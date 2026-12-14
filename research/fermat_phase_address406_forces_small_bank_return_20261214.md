# One actual Fermat address rules out 19 reads in the small-then-large order

**Lower bound for one-switch strategies.** Using the original raw bank, no 19-read one-error decoder can do all its small-prime queries before its large-prime queries **if it does not repeat a large-prime slot**. Repetitions at the small prime are allowed in the impossibility proof. Combined with [the reverse-order obstruction](https://github.com/eliottcassidy2000/math/blob/26839eb051c8015f5ef3eb76d4f0646e285f426f/research/fermat_phase_one_error_forces_large_bank_interleaving_20261214.md), neither two-block order works at 19 on the no-reread original bank. Fully interleaved depth 19 remains open; this concerns phase recovery, not primality.

Write i=(n−8) mod 1260 for the small-prime address, j=(n−8) mod 64 for the large-prime address, with shared residue i≡j mod 4. Consider the truthful first block with i=406, in class 2. Its queries and stopping time are independent of the actual large label j. After a truthful first block all 16 large labels in this class need to be decoded with one error still available. The exact isolated large budget is eight, so the first block must use at most 11 queries.

But that first block needs **two** differences from every other small address. A competitor from the same class with no more than one discrepancy can mimic any large label, with no further lie. A competitor from any other class with at most one discrepancy is also fatal: each of those classes has a large-prime word at Hamming distance exactly one from some class-2 word, in the ten-slot inventory. On the competitor path all its large replies can be truthful; the class-2 phase can imitate them by spending at most one lie on the sole differing slot, since that slot cannot be reread. Both share the received first-block transcript. This is the special class-2 row of the [exact switch table](https://github.com/eliottcassidy2000/math/blob/25c3c8b977391c3ce77f3880d8934303730a337e/research/fermat_phase_small_first_asymmetric_switch_table_20261214.md).

## Exact multicover witness

At a fixed truthful address, adaptivity before switching only chooses a multiset of slots along that one path. For each rival address put its differing small slots in a 21-bit mask D. The multiset must hit every D at least twice. We can ignore dominated supersets, leaving 362 distinct inclusion-minimal masks. There is **no** 11-element multiset meeting these conditions, even permitting a slot twice. A third copy is never useful for a demand of two. The recursion branches on a deficient mask, trying the first eligible slot that it hits and forbidding earlier choices in subsequent branches. If several still-deficient masks are disjoint even after restricting to eligible slots, their demands add. The exact replay closes the tree after 1,739 calls. Twelve *distinct* slots do meet all constraints, so the single-path requirement itself is exactly twelve.

The restriction on repeats at the large prime matters: simply reading the sole differing large bit multiple times changes the distance obstruction. The theorem is not an impossibility result with both banks rereadable.

```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");

const u=w1[406],Asets=[...new Set(w1.filter((_,i)=>i!==406).map(x=>x^u))].sort((a,b)=>pop(a)-pop(b)),C=[];for(const m of Asets)if(!C.some(c=>(c&m)===c))C.push(m);
let n=0,sol;function go(Y,T,N,d){
 n++;if(d<0)return false;const L=[];let t=0,min=Infinity,l=0;for(const m of C){const req=2-pop(m&Y)-pop(m&T);if(req<=0)continue;const free=m&~(T|N), rem=2*pop(free)-pop(free&Y);if(rem<req||d<req)return false;
 if(rem-req+1<min){t=free;min=rem-req+1;l=req;}L.push([free,req]);}
 if(!t){sol=[Y,T];return true;}L.sort((a,b)=>pop(a[0])-pop(b[0]));let used=0,need=0;for(const [m,j] of L)if(!(used&m)){used|=m;need+=j;}if(need>d)return false;
 let dis=0;for(let m=t;m;m&=m-1){const bit=m&-m;if(go(Y|bit,T|(Y&bit),N|dis,d-1))return true;dis|=bit;}return false;}
const x=go(0,0,0,11);
const yes=[513,724,2255,1921,1336,2493,79,1517,31,2312,2513,961].reduce((m,k)=>m|1<<A.indexOf(k),0);
if(x||n!==1739||C.length!==362||pop(yes)!==12||Asets.some(v=>pop(v&yes)<2))throw Error("cover");
const dist=[];for(let r=0;r<4;r++){
 let d=11;for(let i=2;i<64;i+=4)for(let j=r;j<64;j+=4)if(i!==j)d=Math.min(d,pop(w2[i]^w2[j]));dist.push(d);}
if(dist.join()!=="1,1,3,1")throw Error("large class two separation");
console.log({address:406,dist,C:C.length,repeatAllowedDepth11Nodes:n,witness:yes});

```
