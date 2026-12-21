# The bare strong probe needs at most 31 low bits through 160 gates

The [two-public-vertex strong collar](https://github.com/eliottcassidy2000/math/blob/2f29c53764a45bc435e03a66b16225aae649fda0/research/littlewood-chan-pak-one-probe-no-padding-padics.md) reports H=h+f, where h is the product of the five gate counts 17,23,29,33,37, and f is the corresponding product of 224,272,320,360,376. Thus 2^(3m) divides f at m gates. Unique prime factors distinguish the five-type histograms over the integers.

**At 160 gates the smallest sufficient number of low bits is exactly 31**, across 29,051,001 histograms. The same sharp number holds at 128 gates, across 12,082,785 histograms. A single check at degree 160 now proves the unpadded one-probe result at **every m≤160**, not just at individually enumerated degrees. For 11≤m≤160, extend each candidate product to degree 160 by multiplying by 17^(160−m). This is injective on histograms and invertible modulo 2^31. Hence a degree-160 separation certificate works at every smaller degree; once 3m≥31 the collar correction is invisible at that precision. This argument is a finite check of explicitly given tournament responses, not a claim that arbitrary residues are similarly decodable.

At m=1,…,10, directly test the actual H=h+f; the exact minimum low-bit lengths are:
```
7, 9, 10, 11, 11, 15, 15, 15, 15, 15
```
Thus 31 low bits suffice across the entire tested range, with a smaller read available at the first ten orders. The residue check is about the precision of a count already computed, not the communication needed to compute it or a prescribed-count construction.

## Replay

Reverse the low 40 bits of each product, then sort the reversed integers exactly in a float64 array (there are only 40 bits). The maximum common low-bit length of a pair becomes the longest common prefix, attained by adjacent rows of the sorted list. At 128 and 160 the maximum is 30; no duplicate occurred modulo 2^40. This proves both the insufficiency of 30 bits and the sufficiency of 31.

```js
const check=(M)=>{
const A=[17n,23n,29n,33n,37n], B=40n, MASK=(1n<<B)-1n, pow=A.map(a=>{const p=[1n];for(let i=0;i<M;i++)p.push(a*p[i]&MASK);return p;});
const rev=x=>{x=((x>>>1)&0x55555555)|((x&0x55555555)<<1);x=((x>>>2)&0x33333333)|((x&0x33333333)<<2);x=((x>>>4)&0x0f0f0f0f)|((x&0x0f0f0f0f)<<4);x=((x>>>8)&0x00ff00ff)|((x&0x00ff00ff)<<8);return ((x>>>16)|(x<<16))>>>0;};
const count=(M+1)*(M+2)*(M+3)*(M+4)/24,V=new Float64Array(count);let j=0;
for(let a=0;a<=M;a++)for(let b=0;b<=M-a;b++){const p=pow[0][a]*pow[1][b]&MASK;for(let c=0;c<=M-a-b;c++){const q=p*pow[2][c]&MASK,L=M-a-b-c;for(let d=0;d<=L;d++){const v=Number((q*pow[3][d]*pow[4][L-d])&MASK);V[j++]=rev(v)*256+(rev(Math.floor(v/2**32))>>>24);}}}
if(j!==count)throw Error("size");V.sort();let max=-1,duplicates=0;
for(let i=1;i<count;i++){const a=V[i-1],b=V[i];if(a===b){duplicates++;continue;}const h=Math.floor(a/2**32)^Math.floor(b/2**32), l=(a|0)^(b|0);
const z=h?Math.clz32(h)-24:Math.clz32(l)+8;max=Math.max(z,max);}
return {M,count,max,bits:max+1,duplicates};};
for(const [m,n] of [[128,12082785],[160,29051001]]){
 const z=check(m);if(z.count!==n||z.duplicates||z.bits!==31)throw Error("precision");
}
const A=[17n,23n,29n,33n,37n],F=[224n,272n,320n,360n,376n];
const want=[7,9,10,11,11,15,15,15,15,15];
for(let m=1;m<=10;m++){
 const W=[];for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++)for(let c=0;c<=m-a-b;c++)for(let d=0;d<=m-a-b-c;d++){
  const L=[a,b,c,d,m-a-b-c-d],prod=B=>B.reduce((u,v,j)=>u*v**BigInt(L[j]),1n);
  W.push(prod(A)+prod(F));
 }
 const d=want[m-1], cnt=k=>new Set(W.map(x=>x&((1n<<BigInt(k))-1n))).size;
 if(cnt(d)!==W.length||cnt(d-1)===W.length)throw Error("small precision");
}
```

The interval beyond 160 up to the known asymptotic regime is not settled by this check.
