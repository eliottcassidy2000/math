# Exact Paley second-moment precision at 17 and 41

For centered reflection-symmetric binary supports of known size, the smallest power-of-two modulus that determines the support from the raw shift second moments is **16 at p=17**, and **8 at p=41**. Here “centered” means the center is known and placed at zero; the raw shift function is not mean-subtracted.

[Euler's general sufficient modulus](https://github.com/eliottcassidy2000/math/blob/8eb5125aaac9c2a6242cd4135d7642f6b9d035d2/research/euler-paley-mod-one-eight-precision-recovery.md) is 2^(2v+1), v=v₂((p−1)/4). Its formula gives v=2 at 17, hence modulus 32, and v=1 at 41, hence modulus 8. The prose example for p=17 should not be taken as a proof of modulus 8: there is an explicit collision. (Likewise v=3 at 97 gives a sufficient modulus 128 by the formula; no sharp bound is claimed here for 97.)

Let f_A(t)=#{x in A : x+t is a nonzero nonsquare}; write R_A(u)=∑_t f_A(t)f_A(t+u), with both arguments cyclic. The following pairs have the same support size and all raw moments congruent at the listed modulus:
```
17 mod 8: A={1,2,4,5,12,13,15,16}, B={1,5,6,7,10,11,12,16}.
41 mod 4: A={3,4,8,10,31,33,37,38}, B={1,2,10,11,30,31,39,40}.
```
At 17 the size together with the nine distinct lag residues modulo 16 distinguishes all 2^9=512 symmetric supports, by the exact enumeration below. For 41 the sufficient theorem supplies the matching upper bound with no enumeration of its full support space.

```js
function raw(p,A){
 const z=[...Array(p).keys()],Q=new Set(z.map(x=>x*x%p));
 const f=z.map(t=>A.filter(x=>!Q.has((x+t)%p)).length);
 return z.map(t=>z.reduce((r,x)=>r+f[x]*f[(x+t)%p],0));
}
function verify(p,A,B,m){
 const u=raw(p,A),v=raw(p,B);
 if(A.length!==B.length||u.some((x,i)=>(x-v[i])%m)||u.every((x,i)=>x===v[i]))throw Error(p);
}
verify(17,[1,2,4,5,12,13,15,16],[1,5,6,7,10,11,12,16],8);
verify(41,[3,4,8,10,31,33,37,38],[1,2,10,11,30,31,39,40],4);
const seen=new Set();
for(let b=0;b<512;b++){
 const a=[];if(b&1)a.push(0);for(let j=1;j<=8;j++)if((b>>j)&1)a.push(j,17-j);
 const key=a.length+":"+raw(17,a).slice(0,9).map(x=>x%16).join(",");
 if(seen.has(key))throw Error("collision mod 16");
 seen.add(key);
}
if(seen.size!==512)throw Error("count");
```

Compare [Hadamard's one-bit parity decoder](https://github.com/eliottcassidy2000/math/blob/74f8193703dc349d9dcca8c63f1176fac57eefa2/research/hadamard-gilbreath-paley-autocorrelation-parity-decoder.md) and the [third-order exact reconstruction](https://github.com/eliottcassidy2000/math/blob/b09e5138229167acd7fdf6c09e609bec7fb16531/research/cauchy-gilbreath-paley-third-moment-reconstructs-marked-set.md). This question trades exact measurement precision against order of the statistic; it is about finite wheel supports, not arithmetic rank or prime adjacency.
