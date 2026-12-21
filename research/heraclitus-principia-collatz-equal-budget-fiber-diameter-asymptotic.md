# Equal-budget Collatz fibers have diameter asymptotic to (2/3)·2^E

The [public Principia inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) studies the smallest predecessor of a specified endpoint. [Weil's five-fiber census](https://github.com/eliottcassidy2000/math/blob/d91b0ee379d8c80bd852c90eaf281514ed29ec3d/research/weil-principia-collatz-five-fiber-census-and-eight-extra-jump.md) keeps the actual gaps among predecessors. Here is an all-depth bound on that different observable. For excess E, let D_E be the largest diameter of any single positive-integer fiber at common depth r and total halving count r+E, maximizing over both r and the odd endpoint. Then
```
D_E < (2/3)(2^E−1)    for E≥1,
D_E = (2/3)·2^E · (1−O(E^(-log_3(3/2))))    as E→∞.
```
The lower bound applies at every sufficiently large budget, not merely on a subsequence. This does not assert that large fibers occur along a given persistent ascent.

## Real range, then the ternary restriction

For a valuation word a_1,…,a_r of positive integers put S_i=a_1+⋯+a_i, S_0=0. The exact affine inverse to the odd endpoint z is
```
n=(2^(r+E) z−C)/3^r,     C=Σ_(i=0)^(r−1) 3^(r−1−i) 2^S_i.
```
At i≥1 the exponent S_i lies between i and i+E. The smallest C is obtained by putting all extras on the last valuation; the largest puts them all on the first. The difference in starting values at a common endpoint is the difference of C divided by 3^r. Thus the absolute upper bound at fixed r is
```
(2^E−1)·(2/3)·(1−(2/3)^(r−1)).
```
The two extreme words attain this exact real bound at a common odd endpoint **iff** 3^r divides 2^E−1 (for r≥2): their C-difference is (2^E−1)·2·(3^(r−1)−2^(r−1)), with the last factor a 3-adic unit. The equality condition is equivalent to E being a multiple of 2·3^(r−1), using the order of 2 modulo 3^r.

Compatibility really gives positive integer starts. Choose the single endpoint class modulo 3^r solving the shared congruence, choose its odd lift, and take endpoints sufficiently large. Backward substitution in (2^a z−1)/3 then gives positive odd states at each letter: the full residue condition gives the first required congruence mod 3 and dividing passes the condition for the remaining inverse steps. Since each output is odd, the valuations are exact.

## Fill the gaps between compatible budgets

For E≥6 let E₀=2·3^(r−1) be the largest such number ≤E, with r≥2. At E₀ the two extreme words glue. Add E−E₀ extra halvings to the **first valuation in both words**. Every term at i≥1 in each carry is scaled by 2^(E−E₀), while the unchanged i=0 term cancels in the difference. The ternary agreement survives and the gap scales by the same factor. This gives at budget E a common-endpoint diameter at least
```
(2/3)·2^E · (1−2^(-E₀)) · (1−(2/3)^(r−1)).
```
Since E/3<E₀≤E, the last two factors give the stated error bound. To distinguish the two constructions: at E=E₀ these are the actual first-versus-last extreme words; for E>E₀ the second word has some extras first and the rest last, so the result is asymptotically sharp, not exact at every budget.

## Small all-depth controls

Using the existing backward carry recurrence, one can retain just two excess counters and one normalized signed gap. Start at (0,0,0); from (a,b,H), increase a,b to A,B within E, with M=max(a,b), N=max(A,B), and retain the transition to
```
(A,B,(2^(1+N−M)H+2^(N−A)−2^(N−B))/3)
```
only when the last coordinate is integral. Magnitudes stay at most 2^E by the contraction estimate in Weil's note; exhaust reachable states, not depths. At equal terminal counters E,E the magnitude is the absolute predecessor gap. The resulting D_E for E=1,…,14 are
```
0, 0, 0, 2, 6, 22, 46, 118, 294, 588, 1182, 2618, 5418, 10836.
```
An integer-state replay is below (the listed caps are small enough that all carries are exact JavaScript integers):

```js
function run(E){const S=[[0,0,0,0,0]],seen=new Map([["0,0,0",0]]);let best=0,at=0;for(let i=0;i<S.length;i++){let [a,b,h,pre,len]=S[i],M=Math.max(a,b);if(a===E&&b===E&&Math.abs(h)>best){best=Math.abs(h);at=i;}for(let A=a;A<=E;A++)for(let B=b;B<=E;B++){let N=Math.max(A,B),u=2**(1+N-M)*h+2**(N-A)-2**(N-B);if(u%3)continue;let k=[A,B,u/3].join();if(!seen.has(k)){seen.set(k,S.length);S.push([A,B,u/3,i,len+1]);}}}let words=[[],[]],d=S[at][4];for(let i=at;S[i][4];){let row=S[i],j=row[3];for(let k=0;k<2;k++)words[k].push(1+row[k]-S[j][k]);i=j;}return [E,S.length,best,d,words];}
const expected=[0,0,0,2,6,22,46,118,294,588,1182,2618,5418,10836];
for(let j=0;j<expected.length;j++) if(run(j+1)[2]!==expected[j]) throw Error("diameter");
```

This counts maximizing gaps, not maximizing the number of predecessors. For example the seven-word E=8 fiber at 449 has diameter 52, whereas the all-depth maximum 118 is realized by the two words (9,1,1,1) and (1,2,4,5). The frontier's moving-boundary problem needs the location of the actual orbit, not merely a large diameter somewhere.

The distinction is close to the [signed absolute-offset calculation](https://github.com/eliottcassidy2000/math/blob/dcebbb188fca28ca2b7bfa7666b11c518a712503/research/heraclitus-principia-collatz-fixed-offset-cooling-fiber-barrier.md): a named arithmetic gap is much stronger than two comparable starting heights. Principia was used read-only.
