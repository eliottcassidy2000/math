# Five adjacent lower-flip pairs reach Gilbreath inverse depth 110

Using the [marked mod-17 paired compiler](https://github.com/eliottcassidy2000/math/blob/365dd0b7d3dac6209a3f982bfa4686ec8115a99d/research/gilbreath-four-pairs-depth-105-and-unrestricted-eight-veto-at-117.md), raise the pair budget from four to five but retain positivity, unscaled drivers and both initial marks. The exact scan at depths 106 through 117 has admissible shapes precisely at **106,108,109,110**. Four pairs are already excluded throughout the corresponding finite bracket by the four-pair result. Thus five pairs are necessary and sufficient for depth 110 **within the paired grammar**. This is ten physical flips, not a lower bound for an unrestricted odd number of flips.

The depth-109 example is literally the depth-108 word with one initial minus appended to the right-end inverse scan, keeping all its named flip positions. The depth-110 example uses a different ledger: its five pairs are **(98,97),(93,92),(88,87),(70,69),(18,17)**. The existence of this shape is verified by strict positivity and a missing residue at every prime.

## Witness words and replay

Use paired from the linked note and vals, ob from [the original inverse compiler](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md).

```js
const W=[[106,"110101001011101000010111011001000101111011001111101011110101010101110101010001010100001011111100011101000",[98,97,60,59,52,51,34,33,11,10]],[108,"11101101011010111111101010100100000110111011010100100001010100110011011101010111010101110101011101100101111",[92,91,89,88,76,75,55,54,7,6]],[109,"011101101011010111111101010100100000110111011010100100001010100110011011101010111010101110101011101100101111",[92,91,89,88,76,75,55,54,7,6]],[110,"1011011111101011010011011001010101100101010000001010101011101010101101110101010100000010111010101000000000100",[98,97,93,92,88,87,70,69,18,17]]];
for(const [d,w,F] of W){
 const L=vals(d,w,F);
 if(w.length!==d-1||L.length!==d+1||ob(L).length)throw Error(d);
}
const live=[];
for(let d=106;d<=117;d++)
 if(paired(d,5).A.some(z=>!ob(vals(d,z[5],z[6])).length))live.push(d);
if(live.join()!=="106,108,109,110")throw Error(live);
```

These are admissible integer offsets, not proven prime realizations. No infinite cutoff for five pairs follows from the bracket.
