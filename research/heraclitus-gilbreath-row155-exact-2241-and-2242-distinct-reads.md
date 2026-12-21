# Exact distinct balanced read budgets just above uniform distance 2240

The [physical uniform bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6547c6744d9d82f5150cbc3f8ef216d1674f8d92/concepts/marked-path-jet-comparison/gilbreath-row155-exact-2240-simple-uniform-bank.md) can be upgraded without repeating a mask or using an unbalanced cut. For minimum distance **2241** the exact cost is **4260** distinct balanced reads. At **2242** it is **4261**. The first bank corrects 1120 wrong answers and the second also tolerates one flagged erasure. These are not uniform-distance claims and do not exceed the ceiling for uniform banks.

In the coordinate masks of that bank, remove **24093** and add **17981, 3559, 31771, 4859, 24213**. The five new masks distinguish every pair and distinguish each pair that the removed mask separated at least twice. Thus every distance increases by at least one. All five are absent from the old bank. Its XOR was zero because its distance from word zero was always even and the words span the coordinates. The new overall parity is **9650**, also absent, and is itself balanced. Append it to obtain distance 2242. This is an inventory-compatible relabeling of [Riemann's five-read replacement](https://github.com/eliottcassidy2000/math/blob/c720f4827b703c72943c6e1df8c3399ac2ec5a2e/research/riemann-gilbreath-row155-19-blocks-exact-plus-one-and-two.md), not an assumption that the uniform maximum decomposes into smaller blocks.

For the lower bound, [Hardy's physical-bank obstruction](https://github.com/eliottcassidy2000/math/blob/5f2c2a5e9fa2537fb083d9eb58cbedb17b201938/research/hardy-gilbreath-row155-two-four-spaces-new-residue-obstruction.md) applies at 2241 = 1 mod 40 and requires ceil((19·2241+9)/10)+1=4260 reads. Puncturing any distance-2242 bank gives a distance-2241 bank, so 4261 is necessary even before requiring balance or distinctness.

## Replay against the source literal witness

```js
// Set hex to the literal witness code block in the pinned source.
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const M=hex.replace(/\s/g,"").match(/.{4}/g).map(x=>parseInt(x,16));
const old=24093, add=[17981,3559,31771,4859,24213], extra=9650;
const p=x=>{let s=0;for(;x;x&=x-1)s^=1;return s};
if(M.length!==4256||new Set(M).size!==4256||!M.includes(old)||[...add,extra].some(m=>M.includes(m)))throw Error("inventory");
const N=M.filter(x=>x!==old).concat(add);
if(N.length!==4260||new Set([...N,extra]).size!==4261||N.reduce((s,m)=>s^m,0)!==extra)throw Error("parity");
for(const m of [...N,extra])if(C.reduce((s,x)=>s+p(x&m),0)!==10)throw Error("balance");
for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
 const x=C[i]^C[j], q=N.reduce((s,m)=>s+p(x&m),0);
 if(q<2241||q+p(x&extra)<2242)throw Error("distance");
}
```
Finite supplied-word fault tolerance only, not a proof of Gilbreath's conjecture.
