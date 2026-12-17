# Seven XORs from six cells under simultaneous Gilbreath faults

On the eleven-site parity menu, tolerate **one sampled cell error and one independent returned-bit error simultaneously**, at unknown locations. Keep fixed physical cameras and fixed XOR outputs. **Six physical cells suffice with seven returned XORs, and seven is optimal at six cells.** Of the 16 six-cell banks that can withstand one cell error, nine have minimum seven returned XORs and seven have minimum nine. This sharpens the [either-fault four-XOR construction](https://github.com/eliottcassidy2000/abstract-structures/blob/1aea81ecea941db06cd80bb59b7c1fa8666ed41a/concepts/guarded-computation/gilbreath-eleven-site-overlap-sensors-and-bits-mixed-faults.md) in a different noise regime. It does not contradict the [five direct copies / thirteen cells](https://github.com/eliottcassidy2000/math/blob/84f4227b455496e893959803e5cb1d69ad1c6fe7/research/gilbreath-direct-xor-pools-mixed-fault-overlap-obstruction.md) result.

## Quotient before coding

For a fixed six-cell bank, let X be all clean cross-class differences, written in F₂⁶. Form F={x+e : x∈X, wt(e)≤2}. This is precisely the set of differences after allowing one cell error on each alternative explanation. A binary linear report map L works iff wt(Lf)≥3 for all f∈F; that exactly disjoins the radius-one report balls. The public [raw-menu replay](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md) generates the ten valid words and fifteen deep port masks. Enumerating its 16 six-cell banks with raw cross-class distance at least three gives a special fact: F has a **linear complement** W=F₂⁶∖F. W has dimension two for nine banks and dimension one for seven. “Complement” here means set complement, not a direct-sum complement.

For the lower bound, take one representative from each coset of W. Distinct representatives have difference outside W, so their L-images constitute a distance-three binary code of size 2^(6−dim W). The usual disjoint radius-one balls require 2^(6−dim W)(r+1)≤2^r. For dim W=2 this rules out r≤6, and for dim W=1 it rules out r≤8. Conversely, map out W by taking the quotient and use a binary distance-three linear code of the matching dimension. For dimension four use the [7,4,3] Hamming code. For dimension five use a length-nine parity-check matrix with nine distinct nonzero columns in F₂⁴ including the four coordinate vectors; its kernel has dimension five and distance at least three. Thus both bounds are attained.

The six coordinates (5,1),(5,3),(5,4),(6,1),(6,2),(8,0) give W={0,27,36,63} in low-bit-first notation. A quotient coordinate system consists of dot products with masks (3,9,17,36). Encoding the resulting four bits in the length-seven Hamming code gives report masks **(46,54,3,60,9,17,36)**. Mask 46, for example, XORs physical positions 1,2,3,5 (zero-based). These masks need not each equal the target. After correcting the report error, the quotient word is compatible with at most one class under a single raw-cell error. In particular the trusted preprocessing here is linear, unlike the three-report local-decode alternative.

## Exact replay of the linear-complement step

Use the code in the linked raw-menu replay down to the definitions of D, P and pc. P records the physical XOR mask of each cross-class pair. Then run:

```js
const byDim={1:0,2:0};
for(let s=0;s<1<<15;s++) {
 if(pc(s)!==6||P.some(x=>pc(x[2]&s)<3))continue;
 const I=D.map((_,i)=>i).filter(i=>s>>i&1);
 const X=P.map(p=>I.reduce((z,i,j)=>z|(((p[2]>>i)&1)<<j),0));
 const F=new Set(X.flatMap(x=>Array.from({length:64},(_,y)=>y)
                                    .filter(y=>pc(y)<=2).map(y=>x^y)));
 const W=Array.from({length:64},(_,y)=>y).filter(y=>!F.has(y));
 if(!W.includes(0)||!W.every(a=>W.every(b=>W.includes(a^b))))
     throw Error("not a subspace");
 byDim[Math.log2(W.length)]++;
 if(I.join()==="1,3,4,6,7,12") {
   if(W.join()!=="0,27,36,63")throw Error("bad kernel");
   const rows=[46,54,3,60,9,17,36];
   if([...F].some(z=>rows.reduce((w,r)=>w+(pc(z&r)&1),0)<3))
      throw Error("bad device");
 }
}
if(byDim[1]!==7||byDim[2]!==9)throw Error("wrong census");
```

This depends on the finite gap menu and on sampling only once per physical site. It is not a proof of Gilbreath or a way around the depth-six collision. The underlying check, whether the cross-class forbidden set leaves precisely a subspace, is transferable to other linear readouts; keeping only its size would not justify taking a quotient.
