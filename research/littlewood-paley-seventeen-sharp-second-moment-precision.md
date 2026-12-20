# The sharp raw second-moment modulus at Paley order 17 is 16

In the [centered Paley support precision problem](https://github.com/eliottcassidy2000/math/blob/8eb5125aaac9c2a6242cd4135d7642f6b9d035d2/research/euler-paley-mod-one-eight-precision-recovery.md), let A be any symmetric subset of Z/17 centered at zero, and let C indicate the nonsquares. Write R=A*A*C*C, the convolution giving the raw second-moment vector, and retain the size of A as a separate read. The exact least power-of-two modulus determining every such A is **16**. In particular, modulus 8 fails even though the support is centered and its size is known. The uniform sufficient formula in the linked proof gives 32 at 17, since v_2((17-1)/4)=2; the exhaustive check below sharpens it at this prime.

An explicit collision modulo 8 is
```
A = {±4,±5,±6},     B = {±1,±3,±7}.
```
Because the rows are symmetric, the entries at lags 0 through 8 determine each full row. They are respectively
```
156,147,137,125,123,125,132,140,145
156,123,145,125,147,125,140,132,137
```
and agree modulo 8. These are two different six-point centered supports. For the upper bound, each of the nine reflection orbits (one singleton and eight pairs) either belongs to the support or not. The following exhaustive integer replay checks all 512 choices, computes their raw named moment rows, and verifies uniqueness of the pair (size, row mod 16). It also gives 192, 192, 466, 512 distinct signatures at moduli 2,4,8,16 respectively.

```js
const p=17,k=9;
const Q=new Set(Array.from({length:8},(_,i)=>(i+1)**2%p));
const C=Array.from({length:p},(_,i)=>Number(i>0&&!Q.has(i)));
const CC=Array.from({length:p},(_,t)=>C.reduce((s,v,j)=>s+v*C[(t-j+p)%p],0));
const banks=[2,4,8,16].map(()=>new Set());
for(let w=0;w<1<<k;w++){
  const A=[];
  for(let i=0;i<p;i++)if((w>>Math.min(i,p-i))&1)A.push(i);
  const R=Array.from({length:k},(_,t)=>{
    let s=0;
    for(const i of A)for(const j of A)s+=CC[(t-i-j+2*p)%p];
    return s;
  });
  [2,4,8,16].forEach((m,j)=>banks[j].add(A.length+":"+R.map(r=>r%m).join(",")));
}
if(banks.map(b=>b.size).join()!=="192,192,466,512")throw Error("signature counts");
```

The finite result is about binary precision of a marked graph statistic, independent of rational elliptic rank and of actual prime starts.
