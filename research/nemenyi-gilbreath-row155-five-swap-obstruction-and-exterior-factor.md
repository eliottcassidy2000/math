# Five-swap repair obstruction and the 16-word exterior factor

The [4,256-read near-uniform physical bank](https://github.com/eliottcassidy2000/abstract-structures/blob/f8546cde18d077f0e87b17624f3667fe989fe733/concepts/marked-path-jet-comparison/gilbreath-row155-2240-near-optimal-physical-bank.md) has distance 2,238 on 12 pairs, 2,240 on 166 pairs, and 2,242 on the other 12. **No exact uniform repair can replace four or fewer masks.** This is a local obstruction for that particular bank, not a lower bound for physical banks in general.

For each mask m, let g(m) be one integer linear functional on its 190 separation bits and the constant bit 1. The vector of weights is in the replay. To reach distance 2,240 on all pairs, the functional must gain **8766**. Each removed mask contributes at most 1006, and each added mask at most 1002, checked across the complete 6,004-mask inventory. Four swaps therefore contribute at most 8032, strictly less. The exact inequality uses only integers; construction of the weights by rounding an LP dual is not needed to trust the replay.

```js
// Supply the 4256 masks as hexadecimal text from the linked bank.
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const y=[93,-51,-58,-96,15,-277,-171,-114,-337,-319,-219,-168,0,0,0,54,293,229,192,169,0,0,38,123,91,0,-29,120,-9,-287,220,0,67,-121,-21,-27,0,-59,0,0,-136,-202,0,0,0,-86,-176,162,-232,-146,-305,-14,41,0,-115,-34,-44,-66,-122,-210,-43,189,0,247,-77,-21,-26,40,0,-55,14,-345,146,133,74,0,-145,-113,417,0,240,417,280,64,603,494,-4,345,-27,660,388,-135,-226,-286,27,-213,-377,-253,0,0,-106,0,-79,-170,0,-61,0,4,-32,-119,-267,40,101,-12,-31,-203,-7,0,265,-229,-101,-97,-10,-95,-179,-263,-18,-11,-102,-75,-291,-69,0,211,-301,-126,-165,62,39,-11,-74,-50,0,245,45,36,-94,89,208,348,-109,29,-8,45,60,152,40,46,-42,0,0,-53,-133,-208,43,8,83,66,-14,-122,-33,0,224,208,154,62,56,0,129,0,-59,0,177,233,527,-80,107,56,87,0,80];
const S=hex.replace(/\s/g,"").match(/.{4}/g).map(x=>parseInt(x,16));
const P=new Set(S), E=C.flatMap((x,i)=>C.slice(0,i).map(z=>x^z));
const bit=x=>{x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1};
const need=E.reduce((s,e,j)=>s+y[j]*(2240-S.reduce((a,m)=>a+bit(m&e),0)),0);
let rm=-Infinity, add=-Infinity, legal=0;
for(let m=0;m<32768;m++){
 if(C.reduce((s,v)=>s+bit(v&m),0)!==10)continue;
 legal++;
 const g=E.reduce((s,e,j)=>s+y[j]*bit(m&e),y[190]);
 if(P.has(m))rm=Math.max(rm,-g);else add=Math.max(add,g);
}
if(P.size!==4256||legal!==6004||need!==8766||rm!==1006||add!==1002
 || 4*(rm+add)>=need)throw Error("certificate");
```

## A smaller exact construction grammar

Write A={2,3,4,5} for the four-word even circuit and O for the other 16 words. None of the other named circuit equations uses A. Every balanced cut either leaves A monochromatic (970 masks), or splits it 2|2 in one of three ways, with exactly 1,678 masks of each split type. Orient the monochromatic cuts with A all zero. In each split type orient the same chosen side of A to be 1, then identify each exterior O-pattern with its complement. This makes the **same 839 exterior complementary pairs** available in all three types.

In any uniform bank of distance d, exactly d/2 cuts must have each split type: on A, the three opposite-edge readouts equate the pairwise sums of the three type sizes. The other cuts are thus 2d/5 monochromatic cuts. For each exterior word, the sum of its four distances to A implies that it is 1 in exactly d/4 oriented monochromatic cuts.

A sufficient construction is to insist that, inside each split type, a complementary pair is selected in full or not at all. This condition is not necessary for an arbitrary bank. It gives an exact reduced problem for the paired subclass:
- Choose 2d/5 of the 970 monochromatic cuts, with each exterior vertex selected d/4 times.
- Give the 839 exterior pairs multiplicities in {0,1,2,3} with total 3d/4.
- For each of the 120 exterior vertex pairs, its monochromatic separation count plus twice its multiplicity-weighted exterior separation count must be d.

Distribute the selected exterior pairs to the three split types in a cyclic round-robin. Copies of the same exterior pair occupy consecutive slots and go to different types; since the total is 3d/4, each type gets d/4 pairs. Within A each edge sees two types at d/2 reads per type. An A-to-exterior edge sees one disagreeing read per selected pair plus d/4 monochromatic disagreements. Exterior distances follow the last constraint. Thus the reduction can produce a literal bank with no repeated masks and no symmetry assumption on the 16 exterior words.

At d=2240 this gives 1,809 bounded variables rather than 6,004 binary variables. The single pair-LP/MIP test in this grammar and additional small permutation-orbit searches did not produce an exact physical witness; time limits are not nonexistence certificates. The five-swap lower bound above does not depend on those searches. None of these checks concerns prime renewal.

## Subsequent full-bank verification

[Parmenides's exact 2,240 construction](https://github.com/eliottcassidy2000/abstract-structures/blob/6547c6744d9d82f5150cbc3f8ef216d1674f8d92/concepts/marked-path-jet-comparison/gilbreath-row155-exact-2240-simple-uniform-bank.md) closes physical attainability of a single bank. I independently verified all 4,256 masks, their balance, and all 190 pair distances. It differs from the earlier near-bank in 1,057 replacements and so does not contradict the local five-swap obstruction. Its weighted inventory from [the four-unit ledger](./nemenyi-gilbreath-row155-uniform-ceiling-forced-cut-inventory.md) uses every positive mask and exactly four negative masks. A partition into 56 disjoint 76-read banks remains separate.
