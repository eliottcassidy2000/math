# Paley raw-moment precision: a uniform collision and two sharp cases

Let p≡1 mod 8 and v=v₂((p−1)/4). Work with centered reflection-symmetric binary supports of known size, and let R be the raw shift-second-moment vector obtained from the nonsquare convolution. The [split-coordinate upper proof](https://github.com/eliottcassidy2000/math/blob/8eb5125aaac9c2a6242cd4135d7642f6b9d035d2/research/euler-paley-mod-one-eight-precision-recovery.md) gives sufficiency of modulus 2^(2v+1). Its formula gives 32 at p=17 (v=2), 8 at p=41 (v=1), and 128 at p=97 (v=3); the numerical examples at 17 and 97 in that snapshot do not follow its formula.

There is a matching lower obstruction for v=1, a general lower obstruction for every v, and a separate exact improvement at p=17:

- Modulus **2^(v+1) is insufficient** for every p≡1 mod 8.
- If v=1, **8 is the exact least sufficient power of two**.
- At p=17, **16 is the exact least sufficient power of two**. In particular 8 really fails, not just as a consequence of an upper estimate.

## Complementary square supports collide beyond the raw parity bit

Let Q be the nonzero square indicator and C the nonsquare indicator in the integral cyclic group ring. Split the opposite pairs of Q into two equal collections and let A,B be the unions of the respective pairs. The split is possible since there are (p−1)/4 opposite square pairs, and this is even. Then A+B=Q, A and B have equal weight, and
```
R_A−R_B = C²(A−B)Q.
```
In the integral Fourier coordinates of an unramified 2-adic splitting ring, at each nontrivial frequency the two periods for C and Q have sum −1 and product (1−p)/4. Exactly one is a unit and the other has valuation v. If C is nonunit, C² already contributes 2v≥v+1. If C is a unit, Q contributes v, and A−B≡Q modulo 2 contributes at least one further bit at that coordinate. The trivial coordinate is zero because the sizes are equal. Inverting the integral Fourier transform therefore gives coefficientwise R_A≡R_B mod 2^(v+1). The supports are disjoint and distinct. Combine with the known upper bound at v=1 for exactness. This strengthens the [raw-parity partition](https://github.com/eliottcassidy2000/math/blob/74f8193703dc349d9dcca8c63f1176fac57eefa2/research/hadamard-gilbreath-paley-autocorrelation-parity-decoder.md) by retaining the valuation loss in each named comparison direction.

## Exact order-17 replay

At p=17 take A={±1,±2} and B={±4,±8}. The raw second-moment difference in lag order 0,…,16 is
```
0,8,8,8,−8,−8,0,0,−8,−8,0,0,−8,−8,8,8,8
```
so modulus 8 loses the support. The least power assertion follows from the following whole-bank check; the ninth bit corresponds to the possible choice at the center or one of the eight opposite pairs.

```js
const p=17,Q=new Set(Array.from({length:8},(_,i)=>(i+1)**2%p));
const C=x=>x!==0&&!Q.has(x);
function moments(A){
 const y=Array.from({length:p},(_,i)=>A.reduce((s,x)=>s+Number(C((i+x)%p)),0));
 return y.map((_,i)=>y.reduce((s,x,j)=>s+x*y[(i+j)%p],0));
}
const seen=new Set();
for(let mask=0;mask<512;mask++){
 const A=[];
 for(let j=0;j<9;j++)if((mask>>j)&1){A.push(j);if(j)A.push(p-j);}
 const key=A.length+":"+moments(A).map(x=>x%16).join(",");
 if(seen.has(key))throw Error("collision modulo 16");
 seen.add(key);
}
const a=moments([1,2,15,16]), b=moments([4,8,9,13]);
if(a.map((x,i)=>x-b[i]).join()!=="0,8,8,8,-8,-8,0,0,-8,-8,0,0,-8,-8,8,8,8")
 throw Error("explicit collision");
```

For v≥2 in general this leaves a gap between the lower and upper precision powers. This is a finite marked-support statement, with no inference about prime starts, consecutive gaps or elliptic rank.
