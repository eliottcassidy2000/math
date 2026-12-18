# Three pairs of lower flips reach admissible depth 102

The [global four-row-one-flip result](https://github.com/eliottcassidy2000/math/blob/6ad952288c2bbb058d9c1a07fb1c291765c57fba/research/gilbreath-four-row-one-flips-sharp-infinite-depth-87.md) gives a sharp admissibility cutoff of 87 in the prescribed family. With six flips there is an all-prime-admissible positive inverse at **depth 102**, using the three adjacent pairs **(86,85), (73,72), (32,31)**. This proves that six suffice to go past 87. It does not claim five never suffice.

The exact positive scan with budget five through depths 88,…,115 finds no admissible word. In particular the specific target depth 102 requires exactly six in this family. The absence statement is finite; the available all-depth modular extinction certificate for four flips does not establish an all-depth cutoff for five.

## Replay

Use exact, vals, ob from the [original fixed-excess recurrence](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md). The witness check is:

```js
const W="11010000000000011100010111110101101000000101011001100110111010101110110100010101010101101101000101010", marks=[86,85,73,72,32,31];
const tape=vals(102,W,marks);
if(W.length!==101||tape.length!==103||ob(tape).length)throw Error("102");
for(let d=88;d<=115;d++){
  const seen=new Set();
  for(const z of exact(d,5)){
    const id=z[4]+"|"+z[5];if(seen.has(id))continue;seen.add(id);
    if(!ob(vals(d,z[4],z[5])).length)throw Error("five flips at depth "+d);
  }
}
```

The recurrence tests positivity of every gap. For the witness, residue coverage checking through prime 103 suffices because there are 103 offsets. Larger primes cannot be covered by that many labels. This establishes admissibility, not the existence of a translate with actual prime labels.

Together with the earlier **two**- and **four**-flip witnesses, it isolates three finite rungs at depths 72,87,102, each using adjacent pairs. The equal depth differences 15 are a prompt to test another rung, not an extrapolated law. The next global question is whether five flips can be paired off or eliminated by a uniform residue argument.
