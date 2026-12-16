# After pinning 27, one opposite-end valuation closes its descent wedge

In the [opposite-wheel first-crossing chart](https://github.com/eliottcassidy2000/math/blob/27f6e64092b008fba2fcd993e64e79f4fef54671/research/collatz-opposite-wheels-first-crossing-descent-certificate.md), three prefix valuations pin the starting point and two suffix valuations exclude a non-descending endpoint. Only **one** suffix valuation is needed if the failed wedge is capped at the marked source rather than at its worst point.

Use odd-to-odd steps and assume the first coefficient crossing is at odd-step count j=37. Write its total exponent as S≥59. The mechanical carry bound is B=Σ_{i=0}^{36}3^(36−i)2^floor(log₂(3^i)), equal to 4,078,094,077,916,566,079. The general failure height cap is 32, as before. Once the prefix (1,2,1) pins x≡27 mod 32, the only possible failing entrance is x=27. Now use the *forward* bound
```
y ≤ floor((3^37·27+B)/2^S) ≤ 28,
```
not the old 32. The last valuation 3 implies 2^3 y≡1 mod 3, i.e. y≡2 mod 3. The only odd y≥27 and ≤28 is 27, which has the wrong residue. Thus the three source valuations and one last valuation certify descent across the entire conditioned chart. With the source already pinned to 27, this is just one additional tail read, besides the independently verified first-crossing flag and count.

There is also an exact additional contact for the lone surviving formal endpoint if a coarser bound is used. The candidate (x,y)=(27,29) would have previous odd value (8·29−1)/3=77. At the smallest crossing exponent S=59, the previous exponent is 56, and the same mechanical numerator caps that value at 74. Thus the last preimage alone rejects 29 without needing its predecessor.

```js
const bound=j=>Array.from({length:j},(_,i)=>i).reduce((s,i)=>
 3n*s+(1n<<BigInt((3n**BigInt(i)).toString(2).length-1)),0n);
if(bound(37)!==4078094077916566079n||
 (3n**37n*27n+bound(37))/(1n<<59n)!==28n||
 (3n**36n*27n+bound(36))/(1n<<56n)!==74n)throw Error("bound");
```

This is a smaller endpoint certificate, not a proof of the crossing flag for every positive integer. In particular coherence of chart transport cannot replace the strict signed comparison.
