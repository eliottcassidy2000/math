# Two independent prime-adjacency selectors at exact span 70

[One optional site](https://github.com/eliottcassidy2000/abstract-structures/blob/76b7b90a9c4947b295db2d5a10e194719b7927dc/abstract-concepts/erdos935-diamond-quantile-cut-deficit-and-gilbreath-swap.md) can change sides of a midpoint invisibly to the next absolute-difference row. Join two selectors along a shared outer gap. For 0<d,e<m the four ordinary gap tapes

    (m, m±d, m∓d, m, m±e, m∓e, m)

have common anchor offsets 0,m,3m,4m,6m,7m, optional offsets 2m±d and 5m±e, and common first difference row (d,2d,d,e,2e,e). All later rows forget both bits; the two named signs at the left of the respective middle pairs recover them. More generally r such joined switches give exactly 2^r tapes within the one-optional-site-per-band model, since each left difference identifies the candidate magnitude and leaves just its sign. This is a combinatorial statement, not a prime realization theorem for all r.

For m=10,d=8,e=4, actual consecutive-prime windows realize all four assignments. The six anchors are 0,10,30,40,60,70. The starts and extra offsets are:

| Start | Extra offsets |
|--:|:--|
| 3660607 | 12,46 |
| 9820189 | 12,54 |
| 143693131 | 28,46 |
| 15418423 | 28,54 |

Trial division over the entire closed window, not just the named sites, is certified by the replay below. The shared first row is (8,16,8,4,8,4).

**Exact floor in this geometry.** A start of 2 is impossible: if m is even the anchor at m fails, while if m is odd the anchor at 4m fails. Thus m is even. For m<10, the six multipliers 0,1,3,4,6,7 cover all residues modulo 5 and m is a unit there. So every valid window must contain 5 as an anchor and start at 3 or 5, too few distinct starts to realize all four masks. Span 70 is attained. The minimum is not claimed for other adjacency switch geometries.

```js
function prime(n) {
  if(n<2)return false;
  for(let d=2;d*d<=n;d++) if(n%d===0)return false;
  return true;
}
const xs=[3660607,9820189,143693131,15418423], anchor=[0,10,30,40,60,70];
for(let k=0;k<4;k++){
  const x=xs[k];
  const expected=[...anchor,k&2?28:12,k&1?54:46].sort((a,b)=>a-b);
  const actual=Array.from({length:71},(_,i)=>i).filter(h=>prime(x+h));
  if(String(actual)!==String(expected))throw Error("prime window mismatch");
  const gaps=actual.slice(1).map((y,i)=>y-actual[i]);
  const next=gaps.slice(1).map((y,i)=>Math.abs(y-gaps[i]));
  if(String(next)!=="8,16,8,4,8,4")throw Error("fold mismatch");
}
```

The [two-port singular-series archive](https://github.com/eliottcassidy2000/math/blob/e34beea229c45dcbdbb549cefda8e460b3b09c12/research/gilbreath-two-port-singular-series-unbounded-positive-interaction.md) measures weight interactions. Here the switches are independent only in the sense that all four choices occur on matched anchors, not that prime occurrences are independent. The [four-prime host](https://github.com/eliottcassidy2000/math/blob/6e26a230ad4cfe2cf60160d85a17267ce8b32368/research/littlewood-gilbreath-four-prime-near-quadratic-parabola-host.md) avoids folded collisions by construction; these windows show that generic restriction misses actual prime input. Neither result resolves the leading wall from 2.
