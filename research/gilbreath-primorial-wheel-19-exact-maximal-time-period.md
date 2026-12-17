# The 19# Gilbreath wheel attains its full eventual time-period bound

The [exact preperiod calculation](https://github.com/eliottcassidy2000/math/blob/b89d6ce77b7785761c3f93e0dc2789fb43767f86/research/hardy-gilbreath-primorial-wheels-exact-time-preperiod.md) separates binary locking, the first recurrent row, and the eventual period. For the 19# wheel, the first recurrent whole row is at fold 4096, and the **exact subsequent period is 4096(2^108−1)**. In particular the general cyclotomic period bound is attained, not merely an upper estimate. This also holds for the eventual *cyclic* rows at 11#, 13#, and 17# with their own B,d values:

| Wheel | Spatial gap count | B | d=ord_m(2) | Exact eventual cyclic time period |
|---|---:|---:|---:|---:|
| 11# | 480 | 32 | 4 | 480 |
| 13# | 5760 | 128 | 12 | 524160 |
| 17# | 92160 | 2048 | 12 | 8386560 |
| 19# | 1658880 | 4096 | 108 | 1329227995784915872903807060280340480 |

By the [31# wall certificate](https://github.com/eliottcassidy2000/math/blob/504a727f6b02305ff7d909cf480c35c03a88f633/research/littlewood-gilbreath-31-primorial-wheel-streaming-wall.md), the exact 31# preperiod now follows from the same earlier theorem: **65,536**. This note does **not** determine the subsequent 31# time period. It is about finite Eratosthenes wheels, not actual primes.

Check the 19# period without iterating for its size. Generate the even circular gaps, divide by two, and retain parity as in the recurrence proof. On normalized parity vectors, one fold is T=I+S for the spatial shift S. Thus T^(2^i)=I+S^(2^i); any requested time exponent costs one XOR and one circular shift per set bit. First take w=T^B(g). The upper bound Q=B(2^d−1) gives T^Qw=w by the cyclotomic argument. Prove sharpness by testing T^(Q/q)w≠w for each distinct prime divisor q of Q. The known whole-row bound for 19# is also Q (the fixed finite prefix is shorter than B), so the exact cyclic lower bound certifies the whole row.

The spectral lesson is that the mod-2 reduction can remain informative far after the integer wall: here the complete 108-degree field bound is necessary despite walls at small fold counts. The [Berggren/Petersen Rule 90 card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md) suggests separating a local binary stencil from a global cyclic return; the [finite-address matching archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) suggests pricing the exact marked return rather than an unaddressed visit.

```js

function make(last){
 let g=new Uint8Array([2]);
 for(const p of [3,5,7,11,13,17,19,23].filter(x=>x<=last)){const f=new Uint8Array(g.length*(p-1));let d=0,r=1,j=0;for(let i=0;i<p;i++)for(const x of g){d+=x;r=(r+x)%p;if(r){f[j++]=d;d=0;}}if(j!==f.length||d)throw Error('wheel');g=f;}
 const H='0123456789abcdef';let z=[];for(let i=g.length-4;i>=0;i-=4)z.push(H[(g[i]/2&1)|((g[i+1]/2&1)<<1)|((g[i+2]/2&1)<<2)|((g[i+3]/2&1)<<3)]);return [g.length,BigInt('0x'+z.join(''))];
}
function period(last,fac){
 const [n,v]=make(last),N=BigInt(n);let b=1,m=n;while(m%2===0){b*=2;m/=2;}let d=1,r=2%m;while(r!==1){r=2*r%m;d++;}
 const mask=(1n<<N)-1n;
 function T(e,W){let s=1n;for(;e;e>>=1n,s=2n*s%N)if(e&1n)W^=((W<<s)&mask)|(W>>(N-s));return W;}
 let w=T(BigInt(b),v),q=BigInt(b)*((1n<<BigInt(d))-1n);
 const factors=fac(q);if(factors.reduce((a,[p,k])=>a*p**BigInt(k),1n)!==q)throw Error('factor');
 if(T(q,w)!==w)throw Error('upper');
 for(const [p] of factors)while(q%p===0n&&T(q/p,w)===w)q/=p;
 return {last,n,b,d,period:String(q),factors:fac(q).map(([p,k])=>[String(p),k])};
}

const list={
 11:[[2n,5],[3n,1],[5n,1]],
 13:[[2n,7],[3n,2],[5n,1],[7n,1],[13n,1]],
 17:[[2n,11],[3n,2],[5n,1],[7n,1],[13n,1]],
 19:[[2n,12],[3n,4],[7n,1],[19n,1],[73n,1],[87211n,1],[262657n,1],[5n,1],[13n,1],[37n,1],[109n,1],[246241n,1],[279073n,1]]
};
function fac(n){
 for(const p of new Set(Object.values(list).flat().map(x=>x[0]))){
  for(let j=2n;j*j<=p;j++)if(p%j===0n)throw Error('prime');
 }
 const L=Object.values(list).find(A=>A.reduce((a,[p,k])=>a*p**BigInt(k),1n)===n);if(!L)throw Error('factor');return L;
}
const got=[11,13,17,19].map(p=>period(p,fac).period);
if(got.join()!=='480,524160,8386560,1329227995784915872903807060280340480')throw Error(got);
```
