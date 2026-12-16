# A ternary endpoint decodes the marked odd-hop suffix

Fix the signed odd-hop map \(F_a(x)=(3x+\epsilon)/2^a\). Use the persistent chart \(x\equiv-\epsilon\bmod3\), equivalent to the table label \(4x+\epsilon\) being divisible by 3. Suppose that the known gap alphabet \(A\) contains at most one representative of each of \(1,3,5\bmod6\); the representatives need not be the smallest ones.

**Exact endpoint theorem.** The last \(r\) gaps in \(A\) are recoverable from the single endpoint modulo \(3^{r+1}\). For two differing \(r\)-gap words whose maximal common suffix has length \(s<r\), the valuation of the difference between their endpoints is exactly \(s+1\), independent of the starts. Every word has infinitely many actual positive odd realizations on each rail. If \(|A|\ge2\), the modulus \(3^{r+1}\) is sharp among the raw single mod-\(3^j\) endpoint reads.

Indeed, \(3x+\epsilon\equiv-2\epsilon\bmod9\) on the chart, so \(F_a(x)/\epsilon\bmod9\) is respectively \(8,2,5\) for \(a\equiv1,3,5\bmod6\). These are distinct and all lie in the persistent class. Peel the last depth via \(x=(2^a y-\epsilon)/3\), costing one ternary digit, and repeat. At the first disagreement reading backwards the two predecessor endpoints are equal mod 3 but unequal mod 9. Each of the subsequent common maps multiplies the difference by \(3/2^a\), adding exactly one to its 3-adic valuation. For sharpness use two words differing only in their oldest depth. For realization prescribe the exact dyadic cylinder for the depth word, including terminal oddness; impose the independent source condition mod 3 by CRT.

Thus eligible endpoints occupy exactly \(|A|^r\) residue classes modulo \(3^{r+1}\). If \(A\) has two letters, any interval of length \(L\) contains \(O(L^{\log_3 2})\) points with that much certified prehistory, taking \(r=\lfloor\log_3 L\rfloor\). Also, once \(3^{r+1}>L\), two distinct endpoints in the interval cannot have the same last \(r\) gaps. This retains a bounded-alphabet interior record in one growing read; it is compatible with [Hardy's fixed-modulus aliases without the alphabet mark](https://github.com/eliottcassidy2000/math/blob/70c398504f461ad184e588e84d406f6741916871/research/collatz-fixed-endpoint-phases-hide-linear-many-broken-gaps.md) and extends the [single low trit](https://github.com/eliottcassidy2000/math/blob/e5e5984a2eb3835adc910c07d1e78691cc0f3129/research/collatz-ternary-endpoint-mark-separates-identical-log-clocks.md).

## A stronger forward bound for the specific alphabet \(\{1,3\}\)

On any nonrepeating stretch whose odd-to-odd depths are all 1 or 3, the odd heights in any translated interval of length \(X\) satisfy
\[
F(X)\ll X^\beta/\sqrt{\log(2X)},\qquad
\beta=\alpha H_2(p)=0.550110749\ldots,\quad \alpha=\log_3 2,\quad
p=(1/\alpha-1)/2 .
\]
Here \(p\) is the critical fraction of depth-three hops. In contrast with fixing the number of odd hops, use the **same shortcut time** \(k=\lfloor\log_2 X\rfloor\) for all starts, and stop at the first odd-source position at or after that time. The terminal checkpoint is at \(t=k,k+1,\) or \(k+2\). At most \(k+2\) odd starts near the finite end are missing a full certificate and may be charged separately.

For exact \(t\) and hop count \(o\), the word contains \((t-o)/2\) depth-three letters, so there are at most \(\binom{o}{(t-o)/2}\) admissible words. Each has one parity cylinder modulo \(2^t\), hence at most a bounded number of starts in the interval. At \(o\ge \alpha t-D\), sum over feasible \(o\) in increments of two. Writing \(b=(t-o)/2\), the ratio of consecutive counts is
\[
\frac{\binom{o+2}{b-1}}{\binom{o}{b}}
=\frac{(o+2)(o+1)b}{(o-b+3)(o-b+2)(o-b+1)}.
\]
It decreases with \(o\): the two first factors can be paired with denominator factors as \((o+2)/(o-b+3)\) and \((o+1)/(o-b+2)\), each nonincreasing as \(o\) rises at fixed \(t\), while \(b/(o-b+1)\) decreases. Its limiting supremum here is \(p/(1-p)^3<1\). Stirling at the left endpoint gives \(O(X^\beta/\sqrt{\log X})\).

For \(o<\alpha t-D\), group separately by \(t\) and \(o\), and charge images within the same stretch. The affine carry is \(O(X^{\log_2(3/2)})\), and the interval length at depth \(j\) below the cutoff is at most \(C X\,3^{-D-j}+O(X^{\log_2(3/2)})\). Injectivity is used only within each fixed-time cohort. Sum the short cohorts by induction at \(X^\eta\) for any fixed \(\eta\in(\log_2(3/2),1)\); the logarithmically many such costs are negligible. The longer intervals charge a constant times \(3^{-D\beta}\sum_{j\ge0}3^{-j\beta}\) of the induction budget (three possible times). Choose \(D\) to make this less than \(1/2\). This closes the induction exactly as in the [translated occupancy recursion](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md). All even intermediate states in the stretch are a union of at most three fixed dyadic multiples of its odd landing heights, so the same estimate holds for the full stretch. Neither the alphabet assumption nor its persistence is forced on arbitrary escaping orbits.

## Exact residue replay

```js
for(const e of [-1,1]) for(let r=1;r<=8;r++){
 const m=3**(r+1), mod=x=>(x%m+m)%m, inv2=(m+1)/2;
 const pow=(x,k)=>{let v=1;while(k--)v=mod(v*x);return v};
 const cols=[1,3,5].map(j=>pow(inv2,j));let A=[{y:mod(-e),w:""}];
 for(let j=0;j<r;j++)A=A.flatMap(({y,w})=>cols.map((c,g)=>({y:mod((3*y+e)*c),w:w+g})));
 const groups=Array.from({length:r+1},()=>new Map());
 for(const {y,w} of A) for(let s=0;s<=r;s++){
  const q=3**(s+1), k=y%q, w0=s?w.slice(-s):"";
  const C=groups[s];
  if(C.has(k)&&C.get(k)!==w0)throw Error("suffix ambiguity");
  C.set(k,w0);
 }
 if(groups.some((C,s)=>C.size!==3**s))throw Error("wrong cylinder count");
}
console.log("All marked suffix partitions through eight gaps.");
```
