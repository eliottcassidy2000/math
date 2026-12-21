# One extra site buys lower bit costs on the hundred-panel fixture

The [sharp minimum-site costs](https://github.com/eliottcassidy2000/math/blob/7fbf40af45e12b094b94eb65125179c9c493db0e/research/heraclitus-gilbreath-physical-anchors-sharp-attempted-bit-cost.md) are 73 fixed bits at 18 sites and 49 adaptive bits at 10 attempts. Charge the same full residue widths, including erased attempts. Allowing one more site or attempt gives upper bounds **68 fixed bits at 19 sites** and **36 adaptive bits at 11 attempts**. No global optimality at the new budgets is asserted.

The eight isolated components keep their previous fixed bank of total width 40. The two overlapping panels have 146 wrong tapes in the supplied actual-transcript fixture. For the fixed bank use:
- 435679 mod 31 (5 bits),
- 435733 mod 7871 = 17×463 (13 bits),
- 435763 mod 799 = 17×47 (10 bits).

The three reports individually reject 121, 140, 128 wrong tapes respectively, and every pair rejects all 146. Total 40+28=68.

For feedback start the overlap at 435679 mod 19 (5 bits).
- If erased, read 435763 mod 3 and 435733 mod 7871 (2+13 bits).
- If successful, read 435733 mod 31 (5 bits). If that is erased, replace it with 435763 mod 141=3×47 (8 bits).

Each retained pair rejects all 146. The overlap clean cost is 10 and its worst cost is 20. Try the mod-3 primary at each isolated panel (16 bits). Buy its existing reserve only after an erasure; the largest reserve is 6 bits. At most one side experiences erasure, so the total worst cost is max(16+20,16+6+10)=36. Every branch uses at most 11 physical attempts.

## Replay

Reuse G from [Weil's fixture reconstruction](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) through its definition. This certificate uses individual composite vetoes only; allowing joint CRT inconsistencies could further lower the costs.
```js
const H=G.filter(o=>o.p===435817||o.p===435859);
const tests=[
 [435679,[19]], [435763,[3]], [435733,[17,463]],
 [435733,[31]], [435763,[3,47]], [435679,[31]],
 [435763,[17,47]]
];
const veto=tests.map(([x,Q])=>H.flatMap(({S,C})=>{
 const i=S.indexOf(x);
 return C.map(c=>i>=0&&c.some(y=>Q.some(q=>(x+y-c[i])%q===0)));
}));
for(const [a,b] of [[1,2],[0,3],[0,4],[5,2],[5,6],[2,6]]){
 if(veto[a].length!==146||!veto[a].every((u,i)=>u||veto[b][i]))
  throw Error("missing certificate "+[a,b]);
}
```
