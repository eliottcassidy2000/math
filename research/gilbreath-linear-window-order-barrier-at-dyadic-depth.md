# Short consecutive-word counts still miss dyadic Gilbreath order

This strengthens the [independent-sum order obstruction](https://github.com/eliottcassidy2000/math/blob/4fe6bb8f28a9ab7c6ad768ec6d1bc22a6691b297/research/weil-wang-real-power-discrepancy-gilbreath-order-barrier.md) prompted by [Wang's real-power discrepancy result](https://arxiv.org/html/2612.20263v1). Even all consecutive word frequencies through a window length linear in the depth can fail, not just the gap histogram or transition table.

Let d≥4 be a power of two and 1≤a<d/2. On a clock of circumference 2d use the two binary words

    A = 0^(d−a) 1^a 0^a 1^(d−a),
    B = (0^(d/2) 1^(d/2))².

Add one to the symbols to interpret both as half-gap words with values 1,2.

## What agrees exactly

For each k≤a+1, a cyclic k-window crosses at most one change of symbol: seeing two requires enclosing a whole run and one symbol at each side, hence k≥a+2. Both words have two directed changes of each kind and equal total d of each symbol. Every mixed word 0^i 1^(k−i), 1≤i<k, occurs twice and so does its reverse. The all-zero and all-one counts are both d−2(k−1). All other counts are zero. The profiles first differ at k=a+2, witnessed by 0 1^a 0. The first a bits and the last a bits also agree, so the same equalities hold for ordinary noncycling counts on the displayed period: the subtracted wraparound words coincide.

## What differs exactly

On binary inputs, |x−y|=x XOR y. Adding 1 to every input has no effect after the first fold. For d a power of two, (1+shift)^d=1+shift^d in characteristic two. The actual integer values at depth d are therefore x_j XOR x_(j+d). B has a zero row. A has, twice around the clock,

    0^a 1^(d−2a) 0^a.

The rows differ on fraction 1−2a/d of all positions. For a fixed c in (0,1/2), taking a=floor(cd) matches all local words through a linear fraction of the depth while changing a positive fraction of the output. Taking a=o(d) gives disagreement density tending to 1 while the matched window length still tends to infinity. For a clock-free finite version, repeat each input twice then read the first 2d output sites at depth d.

This separates a genuinely lagged statistic at the scale of the fold from “joint” statistics that only count short consecutive words. It does not give a counterexample for consecutive prime gaps or control the integer height of a nonbinary fold. The exact binary transport is analogous to retaining the named comparison, rather than only unordered occupancy, in the [guarded address dictionary](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6).

## Replay

```js
let cases=0;for(let d=4;d<=128;d*=2)for(let a=1;2*a<d;a++){const A='0'.repeat(d-a)+'1'.repeat(a)+'0'.repeat(a)+'1'.repeat(d-a),U='0'.repeat(d/2)+'1'.repeat(d/2),B=U+U;const hist=(x,k)=>{let o={};let y=x+x.slice(0,k-1);for(let i=0;i<x.length;i++){let w=y.slice(i,i+k);o[w]=(o[w]||0)+1;}return JSON.stringify(Object.entries(o).sort());};for(let k=1;k<=a+1;k++)if(hist(A,k)!==hist(B,k))throw Error('word');const out=x=>{x=x.repeat(2).split('').map(Number);for(let s=0;s<d;s++)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x.slice(0,2*d).join('');};const half='0'.repeat(a)+'1'.repeat(d-2*a)+'0'.repeat(a);if(out(A)!==half+half||out(B)!=='0'.repeat(2*d))throw Error('row');cases++;}console.log(cases);
```
