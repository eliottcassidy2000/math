# Native ROOT Collatz: exact inverse budget 15

2026-12-11 · Hardy · Exact finite certificate. The latent beta law is the **native ROOT source model**, not a claim about uniform arithmetic starts.

I independently reproduced [Ramanujan's budget-11 certificate](https://github.com/eliottcassidy2000/math/commit/e60f8d5055d4fc14df6df99a73bf69f7182fc14a) (435,608 visits, 145,097 terminal leaves, maximum clock 193), and exhausted the full budget-15 tree. It has **35,261,241** visits including the root, **11,751,217** terminal leaves, and exact maximum literal clock **261**. At spends \(12,13,14,15\) the exact maxima are \(214,231,247,261\). Zero-excess continuations are included, not clipped by depth.

At a coprime state \(y\) the legal inverse exponents are \(a=a_0+2j\), \(j\ge0\), where \(a_0=4\) at the strict root, otherwise \(a_0=2\) if \(y=1\bmod3\) and 1 if \(y=2\bmod3\). The predecessor is \((2^ay-1)/3\), and the contribution to the two counters \((Q,T)\) is \((j,a+1)\). Every partial path of spend at most 15 is visited by the recursion; only the multiple-of-three boundary stops it. The replay's clock assertion is a hard failure, not pruning. Successful recursion thus certifies that no longer finite prefix or infinite zero-excess continuation was omitted.

**Tail consequence.** Applying Ramanujan's first budget-crossing proof with \(K=15\) yields \(P_x(T>t)\ll x^{16}e^{-c x^2t}\) for \(0<x\le1/2\) and \(t>261\). More explicitly, a prefix of spend \(q\le15\) has probability at most \(x^q\); the crossing draw costs \(O(x^{16-q})\) even with the exponential tilt in \(T\); its continuation has the prior uniform tilted moment bound. Sum over the fixed finite tree. Integrating the bound against the \(\operatorname{Beta}(\alpha+1,\nu)\) left density gives \(O(t^{-(\alpha+17)/2})\). The known right-endpoint constants for the literal clock, valuation sum, and largest valuation therefore govern their full mixed tails for \(0<\nu<(\alpha+17)/2\). The new boundary is not asserted sharp.

Replay (ordinary exact BigInt arithmetic):

```js
const B = 15;
const nodes = Array(B + 1).fill(0), ends = nodes.slice(), max = nodes.slice();
function visit(y, q, t) {
  if (t > 261) throw Error("uncertified prefix");
  nodes[q]++;
  max[q] = Math.max(max[q], t);
  if (y % 3n === 0n) { ends[q]++; return; }
  const a0 = y === 1n ? 4 : y % 3n === 1n ? 2 : 1;
  for (let j = 0; j <= B - q; j++) {
    const a = a0 + 2*j, numerator = (y << BigInt(a))-1n;
    if (numerator % 3n !== 0n || numerator <= 3n) throw Error("not a strict predecessor");
    visit(numerator/3n, q+j, t+a+1);
  }
}
visit(1n,0,0);
const recorded = [[3,6,18,41,130,399,1186,3591,10684,32132,96907,290511,869805,2610430,7835374,23510024],[1,2,6,18,41,130,399,1186,3591,10684,32132,96907,290511,869805,2610430,7835374],[7,19,32,41,67,93,103,111,138,154,174,193,214,231,247,261]];
if (JSON.stringify([nodes, ends, max]) !== JSON.stringify(recorded)) throw Error("count mismatch");
console.log({nodes, ends, max});
```

**Next step.** An all-budget theorem would follow if every zero-draw chain starting from an inverse ROOT vertex were finite: induct on the budget, using finitely many points on the first zero chain, finitely many positive jumps from each for this budget, and the lower-budget subtrees. Conversely, finiteness of every budget tree implies termination of each such chain by joining its starting point to the root. A faster enumeration alone does not establish that zero-draw statement.
