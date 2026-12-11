# Exact two-drop collisions and the weak-bias top-r erasure law

This closes the optimizer gap in [Kaczynski's weak-bias record process](kaczynski_binary_erasure_weak_bias_marked_poisson_20261211.md), sharpening [Hadamard's fixed-bias interval argument](hadamard_binary_erasure_multiple_repair_islands_20261211.md). The new input is an exact regenerative collision probability, not a union bound over possible endpoints.

Let \(S\) be the signed walk of an independent binary word of length \(n\); plus probability \(p=(1+\mu)/2\), with \(0<\mu\le\mu_{\max}<1\) possibly varying with \(n\). Set \(m=n\mu^2\to\infty\) and \(\rho=(1-p)/p\). Write \(D_{(1)}\ge D_{(2)}\ge\cdots\) for the ranks of **completed** record excursion depths. For every positive integer sequence
\[
 r=o\!\left(\sqrt{m/\log m}\right),
\]
with probability tending to one the optimal extra retained count of a binary subsequence with at most \(2r+1\) runs, beyond the observed majority, is exactly \(\sum_{i=1}^r D_{(i)}\). (The same run condition is the strict degree-\(2r\) polynomial separator condition on distinct ordered addresses.) There is an optimal witness with one negative interval in each of those \(r\) records. For fixed bias this strengthens the sufficient range to \(o(\sqrt{n/\log n})\). It is not a necessity result at the boundary.

In the vanishing-bias case and for fixed \(r\), this identifies the actual near-optimal cutoff result with the top \(r\) of the continuous time–height Poisson process of intensity \(dt\,e^{-x}dx\): put \(\gamma=\log(1/\rho)\), \(b_n=\log(n\mu(1-\rho))\). The gain satisfies \(\gamma G_{n,r}-r b_n\Rightarrow\sum_{i=1}^r X_{(i)}\). The positions are the limiting independent uniform marks. The [Heraclitus Gaussian length marks](heraclitus_erasure_weak_drift_gaussian_length_marks_20261211.md) therefore apply to these selected intervals as well, with depth/time tie choices. We use the existing marked limits; no deterministic or arithmetic residual independence is assumed.

## Exact collision count

For a fixed integer threshold \(h\ge1\), write
\[
 \pi=\pi_h=\frac{(1-\rho)\rho^h}{1-\rho^{h+1}}
\]
for the probability that an ordinary excursion hits \(-h\) before \(+1\). A drop is an interval \((a,b]\) with \(S_a-S_b\ge h\). To pack the most disjoint drops, greedily take the first possible end, reset the running maximum there, and repeat. Indeed any other first drop ends no earlier, so moving its end left cannot obstruct any later interval. This holds even when consecutive drops share an endpoint (their half-open index sets are disjoint).

Let \(F_j(d)\) be the probability of at least \(j\) such drops before hitting \(+d\), starting from zero. There are exactly \(d\) ascending record excursions before that hit. If the first successful one has starting level \(i\in\{0,\ldots,d-1\}\), its first depth-\(h\) time is the greedy endpoint, and the distance to the final record becomes \(d-i+h\). By the strong Markov property,
\[
 F_0(d)=1,\qquad F_{j+1}(d)=\pi\sum_{i=0}^{d-1}(1-\pi)^i F_j(d-i+h).
\]
In particular, the probability that a *single* record excursion contains two disjoint drops is exactly
\[
 F_2(1)=\pi\,[1-(1-\pi)^{h+1}].
\]
It is bounded by \((h+1)\pi^2\), and \(F_3(1)\le(h+1)(2h+1)\pi^3\). The two factors of \(\pi\) and the factor \(h+1\) have different meanings: the first descent fixes the new start \(-h\), below \(h+1\) fresh levels still available for the second descent. No excursion length or deterministic cutoff on its duration is needed.

## High-probability exact optimizer

Choose a deterministic \(k=k_n\ge4r\) tending to infinity with \(k=o(\sqrt{m/\log m})\), and choose an integer \(h\) by rounding down
\[
 \frac{\log(n\mu(1-\rho)/k)}{\log(1/\rho)}.
\]
Then \(n\mu\pi_h\) is comparable to \(k\) and is at least \((1-o(1))k\). Furthermore \(h\mu\asymp\log(m/k)\to\infty\). The bound on \(F_2(1)\) implies that no excursion among the first \(\lceil 2n\mu\rceil\) has two deep disjoint drops with high probability, since
\[
 O(n\mu(h+1)\pi_h^2)=O(k^2\log m/m)=o(1).
\]

The actual number of completed excursions is \(M_n=\max_{j\le n} S_j=n\mu+O_{\mathbb P}(\sqrt n)\). To see this, \(S_n-n\mu=O_{\mathbb P}(\sqrt n)\) by variance, and the difference \(M_n-S_n\) is \(O_{\mathbb P}(1/\mu)\) by reversing the increments and bounding a downward maximum by the gambler's-ruin tail \(\rho^h\). Choose a deterministic \(L_n\to\infty\) with \(L_n k/\sqrt m\to0\). The band of width \(O(L_n\sqrt n)\) about \(n\mu\) contains no depth-\(h\) excursion with high probability, by its length times \(\pi_h\). The incomplete terminal excursion therefore cannot supply a deep candidate. Below the band, independent depth tests give more than \(r\) deep completed excursions with probability tending to one, since the binomial mean is at least \((1-o(1))k\).

A positive-gain interval crossing a new record may be moved forward to the last new record it crosses, increasing its gain and preserving disjointness. Then every interval lies in one record excursion. At most one deep interval is available per excursion, and each such deep gain is at most the excursion depth. A shallow interval loses to an unused deep record whenever the list contains at most \(r\) intervals; enough deep records are available. Thus the majority-outside option gives the top \(r\) depth sum, attained by taking record-start-to-minimum intervals. If both boundary signs are minus, there can be only \(r-1\) interior negative intervals plus the two anchored intervals. Their two possibly positive gains together are \(O_{\mathbb P}(1/\mu)\) by the initial and reversed terminal downward maxima. The interior gains are at most the top \(r-1\) sum by the same argument, while the \(r\)-th depth is at least \(h\gg1/\mu\). This excludes the competing lane. Other sign patterns have at most \(r\) negative intervals and were already covered.

## Where the one-island-per-record argument stops

For any integer cutoff \(h\) in this drift regime such that
\[
 (h+1)\pi_h\to0,\qquad n\mu(h+1)\pi_h^2\to\eta\in(0,\infty),
\]
the number of **completed record excursions** having two drops of size at least \(h\) tends to \(\mathrm{Poisson}(\eta)\), and with probability tending to one none has three. Indeed \(F_2(1)\sim(h+1)\pi_h^2\), so on a deterministic \(n\mu\) index block this is the law of small numbers. A relative \(o(1)\) shrinking band enclosing the random record count does not change the rare collision count with high probability. The triple union bound follows from the formula for \(F_3(1)\). This identifies the collision scale, not the limit of the optimizer when collisions occur: two threshold drops in one excursion may still be inferior to the best ranked alternatives in other excursions.

## Three older transfers and the marked board

- [HYP-9161's crossing/landing ledger](https://github.com/eliottcassidy2000/math/commit/dbd62b38f10246a227cc05017c972c41d3a1f4e6) suggested counting how many attempts share one landing instead of counting endpoint choices. Here the exact post-cut record budget is \(h+1\); the deterministic Collatz bound is not used.
- [S6 refinement-floor stopping times](https://github.com/eliottcassidy2000/math/commit/5cf951f8026567493d272f4593620871fefcc465) suggested cutting at the earliest certified event. The first finishing interval is optimal for the packing count and yields a genuine Markov reset in the iid model.
- [HYP-2579 private covering obligations](https://github.com/eliottcassidy2000/math/commit/ccea753ee7526a3405e94264a2ac145e56071858) suggested checking when an unused witness may replace a shallow choice. Here more than \(r\) high records guarantee a private replacement even for a maximizing list with ties. This does not solve the old runner obligation.

The marked spine embeds a bit as a physical arc flip, but record cuts and endpoint budgets are statistics of that ordered spine, not of the unmarked tournament. Nemenyi's same-foot Rule 30 residuals with arbitrarily long quiet memory provide a concrete reason not to infer the reset from the local wiring alone. Separately, the shared collision scale suggests testing rare shared witnesses in Pollock's fixed-target chart; the cubic/norm selector still has no proven renewal or factorization.

The replay compares the greedy threshold count to exact interval DP on all binary words through length 14 and checks the high-record dominance implication whenever its antecedents occur. It verifies the finite combinatorics, not asymptotic rates.

```js
let greedyChecks=0, reductionChecks=0;
function additions(s,h){
 let count=0, top=s[0];
 for(let i=1;i<s.length;i++){
  top=Math.max(top,s[i]);
  if(top-s[i]>=h){count++;top=s[i];}
 }
 return count;
}
function maxIntervalCount(s,h){
 const F=Array(s.length).fill(0);
 for(let j=1;j<s.length;j++){
  F[j]=F[j-1];
  for(let i=0;i<j;i++)if(s[i]-s[j]>=h)F[j]=Math.max(F[j],F[i]+1);
 }
 return F.at(-1);
}
function maxGain(s,r) {
 let F=Array(s.length).fill(0);
 while(r--){
  const G=Array(s.length).fill(0);
  for(let j=1;j<s.length;j++){
   G[j]=G[j-1];
   for(let i=0;i<j;i++)G[j]=Math.max(G[j],F[i]+s[i]-s[j]);
  }
  F=G;
 }
 return F.at(-1);
}
for(let n=1;n<=14;n++)for(let mask=0;mask<(1<<n);mask++){
 const s=[0];
 for(let i=0;i<n;i++)s.push(s.at(-1)+(mask>>i&1?1:-1));
 const exc=[]; let start=0;
 for(let j=1;j<s.length;j++)if(s[j]>s[start]){
  exc.push(s.slice(start,j+1));start=j;
 }
 exc.push(s.slice(start));
 const d=exc.map(e=>e[0]-Math.min(...e)).sort((a,b)=>b-a);
 for(let h=1;h<=5;h++){
  if(additions(s,h)!==maxIntervalCount(s,h))throw Error("bad greedy cut");
  greedyChecks++;
  if(exc.some(e=>additions(e,h)>=2))continue;
  const good=d.filter(v=>v>=h).length;
  for(let j=1;j<good && j<=3;j++){
   if(maxGain(s,j)!==d.slice(0,j).reduce((a,b)=>a+b,0))
    throw Error("bad top-depth reduction");
   reductionChecks++;
  }
 }
}
console.log(JSON.stringify({greedyChecks,reductionChecks}));
```
