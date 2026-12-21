# Nineteen disjoint periods plus the exact one- and two-distance upgrades

Combine the [19 disjoint uniform blocks](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md) with the [five-read replacement at distance 41](https://github.com/eliottcassidy2000/abstract-structures/blob/676de1db8d83b319c12da82a4716938ee05867e0/concepts/marked-path-jet-comparison/gilbreath-row155-exact-distance-41-42.md). A label relabeling makes the replacement fit the entire 19-period bank, not just its own original period.

In the first of the 19 blocks remove coordinate XOR **22407** and add **18087, 13515, 30594, 27084, 22429**. None of these five occurs in any block. The first block rises from distance 40 to distance 41, since the replacements separate every pair and give at least two separations whenever the removed cut gave one. The XOR of the new block is **27704**, also absent from all blocks and replacements. Every original uniform block has XOR zero as a logical mask, because each word is even distance 40 from word zero and the words contain a coordinate basis. Thus adding 27704 gives parity extension for *every* prefix of the packing.

For k=1,...,19, the prefix of k blocks gives the exact optima
```
distance 40k+1 : 76k+4 distinct reads
distance 40k+2 : 76k+5 distinct reads.
```
The lower bounds are the two-four-space obstruction and the odd-to-even parity extension in the linked notes. At maximum height this gives **761 distance from 1448 reads**, which corrects **380 wrong reports without repeating a logical XOR**. There are 1449 reads for distance 762.

## Verification with the published JSON

Use the [literal block data](https://github.com/eliottcassidy2000/math/blob/1a7b999999520162c28d797d2e9aaed6dcd95455/research/shannon-gilbreath-row155-19-disjoint-balanced-banks.json) as bank. The replacement is the image of the earlier 30466 trade under the label permutation [0,15,2,5,4,3,6,9,8,7,14,16,1,10,13,17,11,12,19,18]. This proof needs no search: the following literal check suffices.
```js
const {coordinateWords:C,blocks}=bank;
const extra=[18087,13515,30594,27084,22429], parity=27704, old=22407;
const B=blocks.flat(), S=new Set(B), A=blocks[0].filter(m=>m!==old);
if(B.length!==1444 || S.size!==1444 || A.length!==75 ||
   [...extra,parity].some(m=>S.has(m)))throw Error("inventory");
A.push(...extra);
if(A.reduce((a,b)=>a^b,0)!==parity)throw Error("parity");
function par(x){let s=0;for(;x;x&=x-1)s^=1;return s;}
for(let i=0;i<20;i++)for(let j=0;j<i;j++){
  const w=C[i]^C[j], d=A.reduce((s,m)=>s+par(w&m),0);
  if(d<41 || d+par(w&parity)<42)throw Error("distance");
  for(const block of blocks.slice(1))
    if(block.reduce((s,m)=>s+par(w&m),0)!==40)throw Error("uniform");
}
```
An exact finite budget for this known word language, not a prime renewal step.
