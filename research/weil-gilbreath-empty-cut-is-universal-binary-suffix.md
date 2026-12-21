# The empty-cut test is exact for every binary suffix, at any number of appends

The [three-layer 17-state suffix calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/da71747c9d8e59dc0345289e41875fbc537c1209/concepts/marked-path-jet-comparison/gilbreath-three-gap-195-exact-guard-trade.md) starts with states whose three current bottoms are binary and prunes states that a future old binary driver can eject. In fact **there is nothing to prune, for any number of appends**.

Write `D` for the row operator of adjacent absolute differences, and let `t=(t_1,...,t_k)` be the layer states after the same number of inspected old drivers. If we stop now, the exits are precisely the left diagonal `v_j=(D^j t)_1`, j=0,...,k-1. Adding one old binary driver b changes the state by
`F_b(t)=(|t_1-b|,|t_2-t_1|,...,|t_k-t_(k-1)|)=D(b,t)`.

The triangle of `(b,t)` consists of the old triangle of `t` with one extra column on the **left**. Its left diagonal satisfies `u_0=b, u_(j+1)=|u_j-v_j|` for j<k. Thus if the old diagonal is binary, the new diagonal is binary, since {0,1} is closed under absolute differences. The exits of `F_b(t)` are exactly `u_1,...,u_k`. Repeat for any binary suffix. Conversely, an arbitrary suffix can be empty, so the empty test is required. This proves the equivalence without an inverse fold, an independence assumption between layers, or a fixed number of appends.

## Exact census and sharp height

The counts of nonnegative integer states whose *full* exit vector is binary, for k=1 through 8, are
`2, 5, 17, 82, 573, 5839, 86921, 1890317`.
Enumerate recursively: a safe k-state restricts to a safe (k−1)-prefix. For a prefix p, let d be its right diagonal from top to bottom, and append one scalar a on the **right**. The new last exit is the fold of a through d; all other exits are already safe. It suffices to test a up to 1+sum(d), since above that bound the folding path never reflects and finishes above 1. This enumeration gives the counts, with no stability iteration.

Also every coordinate satisfies `t_i<=2^(i-1)`, sharply. More generally every entry with horizontal displacement j from the left in any row is at most 2^j: the right neighbor is at most the current entry plus the corresponding entry one row down; induct on j using the binary left edge of every row. The state (1,2,4,...,2^(k−1)) attains every bound: each difference row is an initial segment of the original powers of two.

This is the same marked staircase as the [Pascal/Ferrers phase comparison](https://github.com/eliottcassidy2000/math/blob/84e1725f5210fa76e3d160ce8b5b56ecb39a0927/research/shannon-gilbreath-all-pascal-phase-minplus-32-step-rectangles.md) but with an integer closure law instead of a parity relaxation. The [Chan–Pak module reset](https://github.com/eliottcassidy2000/abstract-structures/blob/4b60439b9250f23481285ae7f2579216edef828e/concepts/rooted-size-change/chan-pak-module-reset-factor-budget.md) analogy is precise at one point: the information discarded past the cut cannot change the acceptance condition, although it can change the literal exit bits. The [ranked wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/fef195b2f099a2e749e2ec1b402404bb7f896ea9/concepts/marked-path-jet-comparison/gilbreath-three-gap-full-guard-width-frontier.md) can therefore use the vector of literal exits as its rejection oracle without explicit future-state enumeration.

This does not imply that an old prime edge enters the binary region at any uniform depth, or that any of the future-gap sizes are covered by a given span bound.

```js
let A=[[]], counts=[];
for(let k=1;k<=8;k++){
 const B=[];
 for(const p of A){
  const d=[];let r=p;
  while(r.length){d.push(r.at(-1));r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));}
  const lim=1+d.reduce((s,x)=>s+x,0);
  for(let a=0;a<=lim;a++){let y=a;for(const x of d)y=Math.abs(y-x);if(y<=1)B.push([...p,a]);}
 }
 A=B;counts.push(A.length);
}
if(counts.join()!=="2,5,17,82,573,5839,86921,1890317")throw Error(counts);
console.log(counts);
```
