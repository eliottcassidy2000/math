# Four phase-blind pooled parity reads for the 162-gap wheel

2026-12-19. After the full mod-4 tape has been supplied, the [cap-twelve 162-gap observer](https://github.com/eliottcassidy2000/abstract-structures/blob/8f09ce5cae9145463dc18aa4ea15163eab75edf0/abstract-concepts/gilbreath-cap-twelve-162-gap-mod4-observer-verified-replay.md) needs 100 fixed *physical* mod-8 coordinates (101 with phase recovered). Under a distinct model, where a read is the parity of a prescribed set of high mod-8 bits, the exact fixed budget is **four** for recovering the shape, even with the phase hidden. The very same four parity rows work in all 31,578 nontrivial mod-4 classes. To recover phase as well, add the singleton anchor for an optimal **five** outputs. This is an observer for admissible wheel templates only, not a way to read four individual prime marks or a prime-window realization claim.

**Construction.** Assign the following hexadecimal four-bit label to each coordinate in order, starting at coordinate zero:

    91959411945d89cd0b6b19a1adfa812b481dd615c5ddad1939a2f4ba72d94113f3b389912a2636b5f53b8c3d3cd522c363ba425fc3d268acaa6c2cf530af05272538c2efcf143e6b0e0c74591ce219454d7

Read the four XORs obtained by summing the labels of the positions whose high bit is one. Within a mod-4 class the normalized high-bit tapes differ by one of 2,650 distinct nonzero binary vectors. The replay below checks that every one has nonzero label sum, so the linear map is injective within each class. There is no need to recover the previously given mod-4 class from these outputs. Unknown phase complements the whole high-bit tape after its known low-residue carries have been removed. The XOR of all 163 labels is zero, so complementation leaves each of the four outputs unchanged. The first coordinate is a normalized zero and its raw high bit reads the phase. Since a largest class has nine shapes and eighteen shape/phase states, four and five respectively are information-theoretically necessary.

**One faulty pooled output, shape only.** One erased output needs exactly five fixed parity outputs (append parity of the four labels; deleting an output leaves at most 2^(n−1) possibilities). One wrong output requires exactly seven: pass the four-bit syndrome through the binary single-error-correcting [7,4,3] Hamming encoding, so the seven combined outputs are still fixed linear parity reads. For the lower bound, six outputs with distance at least three on nine shapes would give a length-7 binary code on nine words of distance at least four by appending a parity bit. Summing pair distances over the seven coordinates gives at most 7⌊9²/4⌋=140, whereas distance four would require 4·binom(9,2)=144. This is fault tolerance of the pooled returns, not of their physical input taps.

**Exact verification.** Use the wheel generator and G (map from full mod-4 tapes to the associated shape arrays) from the [standalone replay](https://github.com/eliottcassidy2000/abstract-structures/blob/8f09ce5cae9145463dc18aa4ea15163eab75edf0/abstract-concepts/gilbreath-cap-twelve-162-gap-mod4-observer-verified-replay.md), stopping before its first `const sizes={}`. Append within that scope:

```js
const label=[..."91959411945d89cd0b6b19a1adfa812b481dd615c5ddad1939a2f4ba72d94113f3b389912a2636b5f53b8c3d3cd522c363ba425fc3d268acaa6c2cf530af05272538c2efcf143e6b0e0c74591ce219454d7"].map(x=>parseInt(x,16));
if(label.length!==163||label.reduce((a,b)=>a^b,0))throw Error("not phase-blind");
const diff=new Set();let bins=0,max=0;
for(const C of G.values())if(C.length>1){
 bins++;max=Math.max(max,C.length);const H=new Set();
 for(let j=0;j<C.length;j++){
  const v=C[j].reduce((s,x,i)=>(x&4)?s^label[i]:s,0);
  if(H.has(v))throw Error("collision");
  H.add(v);
  for(let k=0;k<j;k++)diff.add(C[j].map((x,i)=>(x^C[k][i])>>2&1).join(""));
 }
}
if(bins!==31578||max!==9||diff.size!==2650)throw Error("wrong source family");
```
