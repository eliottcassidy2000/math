# Four hidden spikes reach the full cap-ten depth 373

[Hadamard's three-spike result](https://github.com/eliottcassidy2000/math/blob/cd99276cb2b9d869407232088f2a0b189f8e6f1a/research/hadamard-gilbreath-sharp-hidden-two-and-three-spike-depths.md) shows that a genuinely third-order interaction survives the maximum cap-ten depth for three uncapped gaps. The same holds at order four: **depth 373 is both attainable and maximal**. The fixed spacing direction is (383,390,220,372). Every proper subset has zero asymptotic apex slope; the full slope is **6**.

Use five copies of the first of [Shannon's extremal 74-gap arms](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md), with successive shifts X_i H. Take H arbitrarily large and divisible by every odd prime up to 375, so the full word is wheel-admissible. A disabled spike means fixing its shift to one large multiple of the same wheel, not removing its slot. Proper-subset slopes do not depend on the resulting finite offsets. Each arm has half-span 225; the all-enabled normalized apex is

    6 H + 382438070782169381

for H≥89355289875980342, a sufficient (not minimal) affine cutoff. Every proper-subset result is constant for sufficiently large H once the inactive spacings are fixed. The exact depth limit follows from having at most five arms of length 74 plus four spikes, hence at most 374 gaps. These are admissible words, not observed consecutive primes.

## Replay

```js
const W=[..."32432123454234512435343533421215151354323342454321245334353454515121231321"].map(Number);
const X=[383,390,220,372], n=373;
function slopes(mask){
 let a=new Int32Array(n+1);
 for(let i=0;i<4;i++)if(mask>>i&1)a[75*(i+1)-1]=X[i];
 for(let m=n;m>0;m--)for(let j=0;j<m;j++)a[j]=Math.abs(a[j+1]-a[j]);
 return a[0];
}
for(let mask=0;mask<15;mask++)if(slopes(mask))throw Error(mask);
if(slopes(15)!==6)throw Error('full slope');
let a=[],cut=0n;
for(let i=0;i<=4;i++){
 a.push(...W.map(x=>[0,BigInt(x)]));if(i<4)a.push([X[i],-225n]);
}
while(a.length>1)a=a.slice(1).map(([s,c],i)=>{
 s-=a[i][0];c-=a[i][1];
 if(s<0||(s===0&&c<0)){s=-s;c=-c;}
 if(s&&c<0){const b=(-c)/BigInt(s);if(b>cut)cut=b;}
 return [s,c];
});
if(String(a[0])!=='6,382438070782169381'||cut+1n!==89355289875980342n)throw Error('affine replay');
```

All lower-order large-gap tests in this fixed direction miss the growing fourth-order residual. This obstructs summing independent one-, two-, or three-source budgets for the geometric relaxation. It does not establish such an interaction on actual primes or at the prime-2 wall.
