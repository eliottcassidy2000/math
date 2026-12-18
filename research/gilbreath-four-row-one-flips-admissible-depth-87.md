# Four lower flips break the Gilbreath inverse cutoff at depth 87

The [global three-flip cutoff](https://github.com/eliottcassidy2000/math/blob/639dc2604a21a5f9eb95eb4969d32f4a22f87e2d/research/gilbreath-three-row-one-flips-same-sharp-depth-72.md) does not extend to four row-one flips. The smallest budget that can exceed depth 72 in this prescribed admissibility family is exactly four. A witness reaches **depth 87** with flip exponents **83,82,76,75**. These are two adjacent pairs. This is an admissible translation class, not a claim of prime or consecutive-prime occurrence.

The exact [wheel and positivity recurrence](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md) needs no extra register beyond raising the allowed flip count to four. The six-prime modular extinction proof for three flips is not used as a substitute for actual integer witness propagation.

In an exhaustive finite check from depth 73 through 100, the depths admitting this model are
73,74,75,76,77,78,79,84,85,86,87,
with respective numbers of distinct marked sign/flip paths
24,19,18,13,18,6,2,3,5,9,9.
Paths rather than initial residue phases are counted; multiple paths may still generate the same unmarked shape. No global upper cutoff with four flips is asserted.

## Replay, using exact, vals and ob from the cited recurrence

```js
const witness="11000011011011001001011110110010000001001000101011011011001100100010101000101010001001";
const flips=[83,82,76,75];
if(witness.length!==86||vals(87,witness,flips).length!==88||ob(vals(87,witness,flips)).length)
 throw Error("depth 87");
const counts=[];
for(let d=73;d<=100;d++){
 const done=new Set();let tally=0;
 for(const z of exact(d,4)){
   const id=z[4]+"|"+z[5];if(done.has(id))continue;
   done.add(id);
   if(!ob(vals(d,z[4],z[5])).length)tally++;
 }
 if(tally)counts.push([d,tally]);
}
if(JSON.stringify(counts)!=="[[73,24],[74,19],[75,18],[76,13],[77,18],[78,6],[79,2],[84,3],[85,5],[86,9],[87,9]]")
 throw Error(counts);
```

A pair of adjacent lower flips already sufficed once in the two-flip family. This finite witness shows another such pair can coexist before the accumulated excess is read, whereas inserting only a third flip anywhere cannot produce a deeper admissible word. It is the same marked-composition issue as the [paired tournament cut banks](https://github.com/eliottcassidy2000/math/blob/69a32f332c5fa79a474171037948cb05b1748899/research/gilbreath-pascal-two-color-cut-certificate.md): the joint state is not determined by paying for each individual switch in isolation.
