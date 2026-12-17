# The common Collatz suffix has a sharp boundary at the last two landings

This is a fixed-rung dyadic obstruction for the same initial repeated-110 ascent of the surviving (32,32) pair. It is not a further inverse-length exclusion. The [five-move phase dictionary](https://github.com/eliottcassidy2000/math/commit/5ad743f922e0f0a9f4ff4cd027839d51b3b331b9) and [two-landing seam](https://github.com/eliottcassidy2000/math/commit/30c0aca79231b55accff9c80e1470c558ee0a6e2) give the common ending 01011 at landings 4 and 5. We retain a *single fixed rung* rather than letting each landing pass by choosing its own rung.

Write the seed parameter as B=2^(3k)m with k≥7 and m≡1 mod 8, as in the [marked-prefix engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md) and its [two-landing normalization](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md). For landing j=3q+r with r in {1,2}, let A=3^(2q+r), d=7 or 10 respectively and t=3k−j. With reverse length l, odd count h and carry c, the corresponding dyadic square read is
$$
\frac{(A2^l+A3^h)\,2^t m+c-d3^h}{3^h}
= \frac{c}{3^h}-d + A2^t m(1+2^l/3^h).
$$
A shared suffix of length at least seven means c/3^h has the same normalized address y modulo 128 in all its paths: the steps act by y↦2y or y↦(2y−1)/3 and erase incoming carry to that precision. Also 2^l/3^h vanishes modulo 128. Thus the needed class is that of y−d+A2^t m.

* At landings 4 and 5, t≥16. For both to be square in the dyadic field, y−7 and y−10 must differ by 3 modulo 8, so their square residues must be 4 and 1 respectively. This is equivalent to y≡11 (mod 32), the five-move seam.
* With that seam, all landings of the same two types below **3k−2** pass the dyadic square test: for r=1, t≥5 and the normalized read has valuation 2 and odd part 1 modulo 8; for r=2, t≥4 and the read is 1 modulo 8. These criteria are exact for squares in the 2-adic integers.
* At **3k−2**, t=2 and A=3^(2k−1). Since A·m≡3 mod 8, y−7+4Am≡16 mod 32, so the valuation is now 4. The exact dyadic criterion is
  y ≡ 23−4·3^(2k−1)m (mod 128).
  This selects one of the four seven-bit refinements of 01011, namely 1001011, 0101011, 0001011, 1101011 for y=11,43,75,107, respectively. The two extra bits are sharp for this test at fixed k and m: the address y+64 has the same last six moves but fails it.
* At **3k−1**, t=1 and A=3^(2k). The square read is y−10+2Am≡3 (mod 8), **never a square**. Thus no three paths with that *same* suffix and fixed rung can have square reads at 4, 5 and 3k−1, even before the ternary, odd-prime, or height tests.

In the penultimate condition, differing m modulo 32 selects different refinements. If m is kept only modulo 8, the four refinements remain possible in this relaxed local carrier; a sharper restriction on the actual marked seed is a separate check. These statements do not require distinct paths to share any suffix, and a successful dyadic test is not an integer square-source witness.

~~~js
const mod=(x,m)=>(x%m+m)%m;
const S=new Set(Array.from({length:128},(_,j)=>j*j%128));
const end=y=>{let w="";for(let j=7;j>0;j--){const b=y&1;w=b+w;y=((b?3*y+1:y)>>1)&((1<<(j-1))-1);}return w;};
if(String([11,43,75,107].map(end))!=="1001011,0101011,0001011,1101011")throw Error("decode");
for(let k=7;k<=10;k++)for(let m of [1,9,17,25]){
 const A=3**(2*k-1)%32, B=3**(2*k)%8, target=mod(23-4*A*m,128);
 for(let y=0;y<128;y++){
  const common=S.has(mod(y-7,128))&&S.has(mod(y-10,128));
  if(common!==(y%32===11))throw Error("seam");
  if((common&&S.has(mod(y-7+4*A*m,128)))!==(y===target))throw Error("penultimate");
  if(common&&S.has(mod(y-10+2*B*m,128)))throw Error("last");
 }
}
~~~
