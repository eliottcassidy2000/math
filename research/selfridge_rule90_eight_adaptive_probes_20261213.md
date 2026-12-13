# Eight adaptive bits decode the 144 valid Selfridge XOR addresses

Atlas intake: [Hadamard's sharp 24 fixed coordinates](https://github.com/eliottcassidy2000/math/commit/af915487667c7723e9bf245b3c808848d69811df) and [Erdős's structural injectivity](https://github.com/eliottcassidy2000/math/commit/b104f1d3b22b855f8dbff5e5958fbc3eb5b19c18). The inputs here are promised valid, and the number t of Rule 90 rounds is known.

**Exact minimax.** Eight adaptively chosen raw bits suffice at every t≥0 and are necessary because 144>128. Comparing to 24 nonadaptive coordinates at t=0 shows a factor-three advantage for adaptive selection.

**Exact expected cost (uniform on valid inputs).** At t=0 and t=1 the optimal total comparison counts are respectively 1052 and 1048 over the 144 words. For t≥2 the total is 1056 if t≡0,6,9,10,12 mod 14, and 1040 otherwise. Thus some observed times attain the unconstrained binary prefix average 1040/144=65/9; the raw input does not. This is exact for raw coordinate queries, not for arbitrary Boolean encoders or unpromised arithmetic inputs.

**Certificates.** For minimax recursively retain only partitions whose larger half fits the remaining binary capacity. For expected cost, let B(n)=n(ceil(log₂ n)+1)−2^ceil(log₂ n) be the minimum total depth of a binary prefix tree with n equiprobable leaves, as attained by leaves at the two adjacent depths. Splitting into a,b at the first coordinate forces at least 144+B(a)+B(b) comparisons. The replay finds a minimizing first split for which both child trees attain the unconstrained bounds. That requires every child leaf to lie at one of its own two adjacent depths, so it is certified by the same recursion with a lower as well as an upper capacity.

The t-table need only cover 0..15: on the stable image, T^14 is a spatial shift by 18. On the ring `x^36=1`, `(x+x^-1)^16=x^16+x^-16=x^-(18)(x+x^-1)^2`. For every t≥2 this is the required shift identity. A known shift of observations does not change either query optimum.

```js
const M=[2,4,3,12,18,36,9], F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{let z=0n;for(let i=r;i<36;i+=m)z|=1n<<BigInt(i);return z;}));
let W=[];
function gen(i,or,xor){if(i===R.length){if(or===F)W.push(xor);return;}for(const m of R[i])gen(i+1,or|m,xor^m);}
gen(0,0n,0n);
if(W.length!==144)throw Error('count');
const pc=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
const step=x=>((x<<1n)&F)^(x>>35n)^(x>>1n)^((x&1n)<<35n);
const h=n=>Math.ceil(Math.log2(n)), B=n=>n*(h(n)+1)-2**h(n);
const ALL=(1n<<144n)-1n;
for(let t=0;t<=15;t++){
 const A=Array.from({length:36},(_,j)=>W.reduce((m,x,i)=>m|(((x>>BigInt(j))&1n)<<BigInt(i)),0n));
 function probe(balanced){
  const memo=new Map();
  function check(S,d){
   const n=pc(S);
   if(n>2**d||(balanced&&d>=1&&n<2**(d-1)))return false;
   if(n===1)return true;
   const key=S*16n+BigInt(d);if(memo.has(key))return memo.get(key);
   const opts=[];
   for(const c of A){const y=S&c,z=S^y;if(y&&z)opts.push([Math.abs(n-2*pc(y)),y,z]);}
   opts.sort((a,b)=>a[0]-b[0]);
   const ok=opts.some(([_,y,z])=>check(y,d-1)&&check(z,d-1));memo.set(key,ok);return ok;
  }
  return check;
 }
 if(!probe(false)(ALL,8))throw Error('minimax '+t);
 let lower=Infinity;
 const splits=A.map(y=>{const a=pc(y),b=144-a,L=144+B(a)+B(b);lower=Math.min(lower,L);return {y,a,b,L};});
 const check=probe(true), want=t===0?1052:t===1?1048:[0,6,9,10,12].includes(t%14)?1056:1040;
 if(lower!==want||!splits.some(({y,a,b,L})=>L===lower&&check(y,h(a))&&check(ALL^y,h(b))))throw Error('average '+t);
 W=W.map(step);
}
```
