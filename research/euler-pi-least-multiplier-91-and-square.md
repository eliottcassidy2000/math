# Least non-shift multiplier for joint 6/7 tails

Let C be the decimal Cantor set consisting of the all-6/7 tails. Call a positive integer M compatible if there exists irrational x such that both x and Mx eventually have only 6 and 7. By taking a common late shift we can work with x,y in C and Mx-y an integer. Shift-only multipliers are powers of ten.

**The first compatible non-shift multiplier is 91.** In fact x and 91x have joint eventual purity exactly when x itself is eventually 6/7 with no late singleton runs. But **91 squared = 8281 is incompatible**, even if the intermediate product is not observed. The only joint eventual tails for x and 8281x are constant 6, constant 7, and rotations of repeating 6677.

Proof of the finite candidate bank. Distinct C points with first differing digit at j are separated by a number in [(8/9)10^(-j),(10/9)10^(-j)]. An irrational witness has infinitely many distinct shifted tails, and finitely many integer carries Mx-y. Select two distinct ones with the same carry. Comparing their separation with that of their two outputs gives M in [4/5,5/4]*10^Z. Strip powers of ten, which cannot affect eventual purity. Below 91, apart from 1, the only surviving candidates are 8,9,11,12 and 81 through 89.

Exact carry graph. Use integer states c in [ceil((6M-7)/9), floor((7M-6)/9)] and arcs c -> 10c-Ma+b for digit pair (a,b) in {6,7}². The graph is necessary by reading successive digits, and sufficient by telescoping the recurrence and dividing by 10^n, since carries are bounded. Repeated deletion of vertices with no outgoing arc leaves precisely the vertices with an infinite continuation.

```js
function graph(M) {
  const lo=Math.ceil((6*M-7)/9), hi=Math.floor((7*M-6)/9);
  const E=new Map();
  for(let c=lo;c<=hi;c++){
    const row=[];
    for(let a=6;a<=7;a++)for(let b=6;b<=7;b++){
      const d=10*c-M*a+b;
      if(lo<=d&&d<=hi)row.push([d,a,b]);
    }
    E.set(c,row);
  }
  let live=new Set(E.keys()), rounds=0;
  for(;;){
    const next=new Set([...live].filter(c=>E.get(c).some(([d])=>live.has(d))));
    if(next.size===live.size)break;
    live=next; rounds++;
  }
  return [rounds,[...live].map(c=>[c,E.get(c).filter(([d])=>live.has(d))])];
}
const cases=new Map([
  [82,[[54,[[54,6,6]]],[63,[[63,7,7]]]]],
  [85,[[56,[[56,6,6]]]]],[87,[[67,[[67,7,6]]]]],
  [88,[[58,[[58,6,6]]]]],
  [91,[[60,[[60,6,6],[61,6,7]]],[61,[[70,6,6]]],
    [69,[[60,7,7]]],[70,[[69,7,6],[70,7,7]]]]],
  [8281,[[5520,[[5520,6,6]]],[5529,[[5611,6,7]]],[5611,[[6431,6,7]]],
    [5612,[[6440,6,6]]],[6348,[[5520,7,7]]],[6349,[[5529,7,6]]],
    [6431,[[6349,7,6]]],[6440,[[6440,7,7]]]]]
]);
for(const M of [8,9,11,12,81,82,83,84,85,86,87,88,89,91,8281])
  if(JSON.stringify(graph(M)[1])!==JSON.stringify(cases.get(M)??[])) throw Error(M);
```

Below 91 every surviving graph has only constant loops, ruling out irrational witnesses. At 91 the cycle 60 -> 61 -> 70 -> 69 -> 60 reads 6677, and the loops at 60 and 70 extend either run freely. An arbitrary nonperiodic choice of run lengths at least two produces irrational witnesses. The prefix count is Theta(phi^n): the Perron root satisfies lambda²(lambda-1)²=1, and any input prefix plus its initial and terminal carries determines its output prefix, giving bounded path multiplicity. At 8281 the four-cycle 5529 -> 5611 -> 6431 -> 6349 -> 5529 again reads 6677, but has no loops. The other components lead to constant loops. Thus the Fibonacci freedom at 91 is exhausted by the second power, even without the middle observation. This is the same distinction as the carried 1111² calculation (3d70cb4), now with a first step that provably permits nonperiodic tapes. Applies to arbitrary real x; no conclusion about which of pi and 8281pi violates eventual purity.

Archive: [998001 deferred carry](https://github.com/eliottcassidy2000/math/commit/9b68ce725f5834e9979eb18d3fe302b73ca80f34), [Zeckendorf six-state carries](https://github.com/eliottcassidy2000/math/commit/35f75aaf04890b51c85fe5006577b9fea3b184db), [ordered odd-table phases](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637). The carry graph also builds on [Riemann's cubic transfer](https://github.com/eliottcassidy2000/math/commit/3d8caaeb4d226249c94387b5115b1918eaa9465c).
