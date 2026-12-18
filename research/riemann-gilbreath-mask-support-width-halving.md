# Nonlinear Gilbreath mask tests depend on occupied width, not the surrounding dyadic pad

The [shifted Pascal mask theorem](https://github.com/eliottcassidy2000/math/blob/835a1fe8f0cbf8e13b7bf24437a9b5024cc07f8d/research/riemann-gilbreath-dyadic-block-pascals-and-single-height-pair-test.md) exhausts binary masks at dyadic lengths through 16. The [odd-mask reduction](https://github.com/eliottcassidy2000/math/blob/021f2e3f57151df0f4e25f3397e185e212aa2d73/research/gilbreath-three-one-mask-pascal-normal-form.md) addresses polynomial Pascal factors. Here is a distinct exact reduction: **doubling the zero pad cannot repair a mask**. It gives a full classification at every dyadic block size for masks whose occupied width is at most 16.

## The exact two-block output, not just an accept/reject rule

Write F_s(w;a,b)=D^s(aw concatenated with bw), for a binary mask padded to length s and any real a,b≥0. Let s be dyadic and assume the occupied positions of the mask fit in s consecutive slots. Put the same mask, padded with zeros to length 2s, in any position at which it fits. Then the length-2s output at the larger step is just the length-s output **translated by the same shift as the mask, with zeros outside**. More precisely, first normalize the first occupied position to zero and compute F_s with trailing zeros; if the first occupied position at length 2s is j (any 0≤j≤2s−occupied_width), copy that smaller output at j, retaining only the slots through 2s−1. The discarded part, if any, is zero.

Consequently a binary mask of occupied width w that works at a dyadic length L≥w already works at the smallest power of two ≥w. No full-width census at a large L is needed to decide narrow support. Every binary mask of width ≤16 at any dyadic L works iff its nonzero portion is a shifted Pascal row. This does not classify wider masks and does not settle the odd-weight normal form for them.

## Proof

Work first on bi-infinite rows and normalize the occupied block origin. At length 2s, each source block a_i w is separated from the next by an address gap strictly greater than s, since the occupied width is at most s. For the first s fine moves their supports cannot meet. Inside a single-source cone the heights are a_i times the binary rule-90 evolution of w. Since s is a power of two, at that time the isolated mask has become two identical copies displaced by s, by the binary Frobenius identity. Thus after s moves the fine tape, seen in s-blocks, is exactly a copy of w at amplitudes
```
..., a_i, a_i, a_(i+1), a_(i+1), ...
```
with the pair of copies of a_i at address blocks 2i−1 and 2i. Now apply the remaining s moves. On an unequal adjacent source pair the output block is F_s(w;a_i,a_(i+1)). On an equal pair, such as (a_(i+1),a_(i+1)), the output is zero: the tape there is scalar times binary and its s-step difference is the XOR of identical masks. The local dependency interval never sees a third source at this stage. We get the small output in the even block position and zeros in the next block, exactly as asserted. Shift equivariance repositions the mask. Since the isolated coarse-pair output sits inside the original support interval (each end outside it is an equal or all-zero block by the same argument, or by beginning the construction at that end), truncating the padded finite output discards only zeros.

For the reverse implication take arbitrary two-entry sources, choose the normalized support at offset zero, and compare the first s cells. Translating the support does not hide a nonzero output: if a small output differs from the intended mask, it differs inside the occupied-span interval. To see the end support directly, apply D^s to two s-blocks. For a candidate output address outside the support span, the entire window sees either only a single amplitude or (for an address between the outer support and the block boundary) a full isolated binary pulse. Its s-step value is then a binary Frobenius output at an unoccupied address, hence zero. Thus the equality at length 2s is equivalent to the equality at length s, not merely a sufficient condition.

## Exact translated-output check

```js
function process(L,s,w,a,b){
 const t=new Uint16Array(2*L);
 for(let i=0;i<w.length;i++){t[s+i]=w[i]*a;t[L+s+i]=w[i]*b;}
 for(let i=2*L-1;i>=L;i--)for(let j=0;j<i;j++)t[j]=Math.abs(t[j+1]-t[j]);
 return Array.from(t.slice(0,L));
}
let v=1,n=0;const rng=()=>v=(Math.imul(v,1664525)+1013904223)>>>0;
for(const L of [4,8,16,32,64,128])for(let k=0;k<96;k++){
 const h=L/2,s=rng()%(h+1),r=(rng()%h)+1,t=Array.from({length:r},()=>rng()>>>31),a=rng()%17,b=rng()%17;
 const X=process(L,s,t,a,b),Y=process(h,0,t,a,b);
 for(let j=0;j<L;j++)if(X[j]!==((j<s||j>=s+h)?0:Y[j-s]))throw Error([L,s,r,a,b]);
 n++;
}
if(n!==576)throw Error("coverage");
```

The archive distinction is the same as in [named Petersen ports](https://github.com/eliottcassidy2000/math/blob/4c6f40fda45615f54d1308a7f93325db2cdf2c7e/research/riemann-codazzi-petersen-kuratowski-energy.md): moving an entire local chart can preserve its exact internal calculation, but it is not a license to replace the nonlinear calculation by an averaged one. These are artificial tapes, not a prime-wall theorem.
