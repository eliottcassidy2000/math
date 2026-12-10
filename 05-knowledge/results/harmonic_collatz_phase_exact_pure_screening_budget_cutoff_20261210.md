# Pure-sign screening becomes exactly optimal at budget twelve

December 10, 2026. [The asymptotic rate expansion](harmonic_collatz_phase_screening_rate_large_budget_expansion_20261210.md) proves that pure-sign screening eventually wins in the Gaussian–exponential boundary. Here the cutoff is exact. For every b≥12 the best single-symbol screening group is all pure cells of either one sign, and its energy is 3b−5. For b=2,…,11 the exact maximum energies are, in order,
    4, 81/10, 784/45, 980/41, 16384/597,
    15123/563, 2916/115, 3969/148, 5184/185, 6561/226.
These are unnormalized weighted squares: divide by the full energy S_b, for which [Euler's beta-integral generating function](https://app.slack.com/archives/C0CR5PHT4LR/p1796885857749919) gives every denominator, to obtain the rate fraction ρ_b.

## An analytic tail beginning at forty

The objective of one same-sign group is P²/W, where P is the sum of positive magnitudes and W the sum of binomial weights. For b≥4 the normalized ratio of any cell is at most one. Adding a pure cell (ratio one, weight one) strictly improves a nonempty group: the numerator of the difference after clearing denominators is 2PW+W−P²>0, using P≤W. Hence any maximizing group contains all 3b−5 pure cells of its sign.

For b≥40, the total full interior energy is less than 61. The b−1 and 1 columns jointly contribute less than 40 by the exact edge counts. At each of degrees 2 and b−2, the two-B-run family contributes at most 60b by its monomial count; the at most 2b−2 one-B-run words contribute at most 18b, since the coefficient magnitude is at most three. These two columns thus add at most 312/(b−1)≤8. For all other interior degrees, fix a red monomial exponent p and the complementary q (p+q=b−3). Its two-B-run count (2p+1)(q+1) is at most b²/2. For a specified red degree the four possible p values have squared multipliers 1,9,9,1. Including the one-B-run contribution therefore gives E_r≤10b²+18b≤11b². The remaining interior energy is at most
    11b² [2/binom(b,3) + b/binom(b,4)] < 13   (b≥40),
since b−j≥0.925b for j≤3. This proves the bound.

If a=3b−5 and x,w denote any nonempty interior signed sum and weight, then x/w≤3/b, x²/w≤61, and
    (a+x)^2/(a+w)−a ≤ [a(6/b−1)+61]w/(a+w) < 0.
The inequality is strict at b=40 and strengthens thereafter. Thus no interior cell is optimal at b≥40.

## Finite exact replay for b=2,…,39

For one sign, sort cells in decreasing normalized ratio. A best group is a prefix. Indeed let μ=P/W be its mean ratio. Adding an outside cell of ratio at least μ/2 improves its energy, by expanding (P+c)²/(W+w)−P²/W. Removing any inside cell of ratio at most μ/2 also improves (when a removal leaves a nonempty group). Thus optimal membership is a ratio threshold, and checking all prefixes suffices even with ties.

The finite replay below expands exactly the [two-letter product](harmonic_collatz_phase_swap_all_budgets_20261210.md) and compares rational objectives by cross multiplication. It finds a strict advantage over pure cells at every budget 4 through 11, and certifies 3b−5 for b=12,…,39. At two the optimal energy is four and at three it is 81/10, as in the earlier boundary calculation. All coefficients are small integers; all ratio comparisons and reductions are integer operations.


```js
function g(n){let D=new Map;
for(let a=0;a<=1;a++)for(let i=0;i<=n-a;i++)for(let j=0;j<=n-a-i;j++)for(let k=0;k<=n-a-i-j;k++){let h=n-a-i-j-k;let word='A'.repeat(a)+'B'.repeat(i)+'A'.repeat(j)+'B'.repeat(k)+'A'.repeat(h);if(!D.has(word))D.set(word,Array(n+1).fill(0));let arr=D.get(word);
for(let p of (i?[0,1]:[0]))for(let q of (j?[0,1]:[0]))for(let r of (k?[0,1]:[0])){let z=a+(i?i-1+p:0)+(j?j-1+q:0)+(k?r:0);let sign=(-1)**(Math.max(i-1,0)+Math.max(j-1,0)+Math.max(k-1,0)+h+p+q+(k?1-r:0));arr[z]+=sign;}}
return D;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let n=2;n<=39;n++){
  const D=g(n), C=[1n];
  for(let j=1;j<=n;j++) C.push(C.at(-1)*BigInt(n-j+1)/BigInt(j));
  let best=[0n,1n];
  for(const s of [1,-1]){
    let v=[];
    for(const row of D.values())
      for(let j=0;j<=n;j++) if(s*row[j]>0) v.push([BigInt(s*row[j]),C[j]]);
    v.sort(([p,q],[r,t])=>p*t===r*q?0:p*t>r*q?-1:1);
    let P=0n,W=0n;
    for(const [u,w] of v){
      P+=u; W+=w;
      if(P*P*best[1]>W*best[0]) best=[P*P,W];
    }
  }
  if(n>=12 && best[0]!==BigInt(3*n-5)*best[1]) throw Error(n);
  const d=gcd(...best);
  console.log(n,(best[0]/d)+"/"+(best[1]/d));
}

```

In the expansion g(n), the five runs correspond to the exterior (1+zA), R(B), S(A), R(B)^(-1) and exterior (1+wA)^(-1). The constant word has no positive-degree contribution. Matching words before taking their sign is essential; using only the per-split squares cannot recover the optimal screening group. This is a symbolic phase-channel calculation.
