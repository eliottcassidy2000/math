# Three exact prime marks delete six consecutive Mondrian checkpoints

The [2m deletion cap and two-sign CRT criterion](https://github.com/eliottcassidy2000/math/blob/2d392a8f1d323657062fbc3854d17da24a12faf8/research/ramanujan-mondrian-two-prime-rounding-holes-superadditive.md) are sharp for m=3 on the fixed 24-tile rectangle. Take **horizontal prime 103** and **vertical primes 89,97**, all at exact valuation one. The weakest chart only requires divisibility by these primes. Refining to exactness deletes six successive gap-one checkpoints, in the order

    103, 89, 97, 97, 89, 103.

The resulting largest rounding gap is **648545060351** in normalized short-side units. This is for the eventual least-gap additive frontier of the specified affine layout, not the Pell frontier or the current stage of the growing square ladder.

## Derivation

Write the actual horizontal scale a=103x and the vertical scale b=(89·97)y=8633y. The normalized signed gap is Ux−Vy=±1 where U=69216,V=2374075. The signs have positive representatives (x,y)=(63214,1843) at −1 and (2310861,67373) at +1. For each sign increasing progression index j adds (V,U) to (x,y). Hence each short side goes up by L=UV=164323975200. In each weak period their sorted phases are 4375420224 and 159948554975, with spacings g=155573134751 and h=8750840449. They alternate, and g is larger.

The terminal digit for each prime amounts to requiring y nonzero mod 89 and 97 and x nonzero mod 103. On the two signs the forbidden progression residues are:

| Sign | mod 89 | mod 97 | mod 103 |
|---|---:|---:|---:|
| − | 88 | 0 | 1 |
| + | 0 | 96 | 101 |

At j=889197 the negative point survives and the positive point loses 103. At j+1 the negative point loses 89, the positive point 97. At j+2 the negative point loses 97, the positive point 89. At j+3 the negative point loses 103 and the positive point survives. The gap between the surviving endpoints is 3L+g. The starting index is −2 modulo the product of the three primes; that is a compact CRT address for the whole six-hole block.

Each prime can remove at most one of four consecutive indices on the same sign. Among any seven consecutive weak positions one sign occurs four times, so there is always a survivor. Thus any gap contains at most seven weak spacings, bounded by 3L+max(g,h); the above block attains it. Shape walls cannot add holes: every forbidden scale ratio is a quotient of numbers supported on primes ≤11 in the [width-product calculation](https://github.com/eliottcassidy2000/math/blob/cbb4972b8d96651d038db1ad825acc956caa6284/research/mondrian-24-affine-collision-spectrum.md), whereas the gap-one scales have a nonzero ratio valuation at 103. Gap one is already primitive.

## Replay

```js
const U=69216n,V=2374075n,L=U*V;
const seed=[[63214n,1843n],[2310861n,67373n]];
const k=889197n, words=[], marks=[];
for(let i=0;i<8;i++){
  const j=k+BigInt(i>>1), s=i%2;
  const x=seed[s][0]+V*j,y=seed[s][1]+U*j;
  const n=U*x,m=V*y;
  if(n-m!==(s?1n:-1n))throw Error("sign");
  words.push([x%103n===0n?103:0,y%89n===0n?89:0,y%97n===0n?97:0]
    .filter(Boolean).join());
  marks.push(n<m?n:m);
}
const g=V*seed[1][1]-U*seed[0][0];
if(g<L-g || words.join("|")!=="|103|89|97|97|89|103|" ||
   marks[7]-marks[0]!==3n*L+g || 3n*L+g!==648545060351n)
  throw Error("rounding witness");
```
