# Overlapping selector sides: an omission threshold controlled by a physical graph

[Euler's fixed-budget multishore law](https://github.com/eliottcassidy2000/math/blob/5867824cb1331537913d4f0b453a6279d1c99803/research/euler-fixed-total-availability-multishore-simplex.md) depends on disjoint optional edges. Here the sides may share physical intervals, and we work near **full availability** rather than halfway. Compulsory stars are supplied.

There are N distinct optional physical intervals in the union. Each side lists its optional intervals in pairs, two per vertex, without an interval repeated *within that side*. Different sides may use the same intervals. Choose exactly r unavailable intervals uniformly from the N. Assume at most O(N) sides. By the [suffix criterion](https://github.com/eliottcassidy2000/math/blob/f3a86297b4a48f6e7277ab41daf41a9af44a30c1/research/gilbreath-moving-mark-optimal-bank-availability-threshold.md), a side is buildable at its own minimum size if each suffix has at least one available interval per vertex. The target is that all sides are individually buildable. There is no extra exclusivity constraint preventing a shared available interval being counted by both sides.

Make a graph G on the N physical intervals: each side contributes one edge joining its two deepest optional intervals (the length-one suffix). Deduplicate these graph edges. If |E(G)|/N→c>0, its maximum degree is o(√N), and r/√N→λ≥0, then
\[
\Pr[\text{all sides buildable}]\longrightarrow \exp(-c\lambda^2).
\]

## Why only named pairs matter on this scale

A length-j suffix fails only if at least j+1 of its 2j intervals are missing. For j≥2, its failure probability is bounded by binom(2j,j+1)(r/N)^(j+1): for any distinct prescribed missing set the exact hypergeometric inclusion probability is at most (r/N) to the power of its cardinality. Sum this geometric upper bound over all j≥2 and over O(N) sides. The result is O(N(r/N)^3)=o(1). Thus, up to o(1), the only obstruction is that the missing set spans an edge of G. A thousand copies of the same bad pair count once, not a thousand times.

## Sparse degrees give a Poisson law

Let X count the edges spanned by the missing set. For λ=0 its expectation tends to zero. For λ>0, compute a fixed factorial moment by choosing an ordered list of distinct graph edges. Disjoint edge lists contribute asymptotically (cλ²)^s at order s, by the exact inclusion ratio (r)_(2s)/(N)_(2s). The number of these lists is asymptotic to |E(G)|^s since the lists with any intersecting pair have count O_s(|E(G)|^(s−1) Δ), where Δ is the maximum degree and the falling factorial notation is used for the inclusion ratio.

For a connected component of a list with v≥3 vertices, choose the first edge in O(N) ways, then follow a spanning tree with O(Δ) options at each new vertex, yielding O_s(N Δ^(v−2)) choices. Requiring all its vertices to be missing charges O_s(N^(−v/2)), so the bound is O_s((Δ/√N)^(v−2)). Isolated-edge components contribute only a bounded factor, and ignoring collisions between components only enlarges the bound. Thus all intersecting types contribute o(1). The factorial moments identify the Poisson law of mean cλ²; alternatively finite Bonferroni truncations give the probability of no edge directly.

## A sharp degree-scale counterexample

Let G be k disjoint stars with k leaves each, so N=k(k+1), |E(G)|/N→1, and Δ is of order √N. Realize each graph edge as a one-vertex selector side. If r/k→λ, the number C of missing centers converges to Poisson(λ), using its hypergeometric factorial moments. Given C=j, all of the k j leaves attached to the missing centers must be available. Sampling the remaining r−j missing leaves from the k² total leaves gives the exact survival factor
\[
\binom{k^2-kj}{r-j}/\binom{k^2}{r-j}\longrightarrow e^{-\lambda j}.
\]
Taking expectation yields exp[−λ(1−e^(−λ))], not exp(−λ²). Thus the o(√N) scale cannot simply be replaced by O(√N). Conversely a path on the same N intervals satisfies the sparse-degree hypothesis and has exact success binom(N−r+1,r)/binom(N,r).

The theorem is about shared physical availability before selecting banks, not an independence claim about prime gaps or an extension of the finite Gilbreath certificate.

```js
const audit = ()=>{
function c(n,k){if(k<0||k>n)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
function star(k,r){let good=0n;for(let j=0;j<=Math.min(r,k);j++)good+=c(k,j)*c(k*(k-j),r-j);return [good,c(k*(k+1),r)];}
function path(n,r){return [c(n-r+1,r),c(n,r)];}
function check(n,E,law){let hist=Array(n+1).fill(0n);for(let x=0;x<1<<n;x++){if(E.some(([i,j])=>(x>>i&1)&&(x>>j&1)))continue;let k=0;for(let z=x;z;z&=z-1)k++;hist[k]++;}for(let k=0;k<=n;k++)if(hist[k]!==law(k)[0])throw Error([n,k]);}
for(let n=1;n<=15;n++)check(n,Array.from({length:n-1},(_,i)=>[i,i+1]),r=>path(n,r));
for(let k=1;k<=3;k++)check(k*(k+1),Array.from({length:k*k},(_,i)=>[Math.floor(i/k),k+i]),r=>star(k,r));
const ratio=([a,b])=>Number(a*10n**15n/b)/1e15;
return [16,64,256].map(k=>[k,ratio(path(k*(k+1),k)),ratio(star(k,k))]);
};
console.log(audit());
```

Archive draws: [fixed-short Chan–Pak fibers](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) distinguish a shared interface from the marked internal ledger; [Mondrian strip completions](https://github.com/eliottcassidy2000/math/blob/1d810cfdfba372dba657f92eab3d19a980e9b49d/research/mondrian-one-axis-overlap-orders-and-strip-dp.md) glue actual names rather than independent copies; [24-cell and permutohedron actions](https://github.com/eliottcassidy2000/math/blob/ac7581aa2e02219d8c75495fb3e3f6f91f8c0551/research/twenty-four-cell-no-regular-s4-action-hurwitz-comparison.md) give a parallel reason not to infer a common incidence structure from matching headline counts.
