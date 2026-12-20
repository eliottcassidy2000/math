# Euler's equal-degree critical cores are the two sharp survival extremes

[Euler's two critical cores with identical degree sequences](https://github.com/eliottcassidy2000/math/blob/1129221245c12b929d0539a9f44317d7eda0654e/research/euler-selector-same-degrees-different-critical-overlap.md) give different limits for rebuilding overlapping banks. In the whole class of half-regular cores at that scale, these limits are the **sharp upper and lower bounds for every omission intensity**, not just two examples. A triangle statistic controls the gap to either bound.

## Model and sharp limits

A pair core has s_N ∼ a√N physical intervals, with all other vertices isolated in the last-pair graph. Uniformly omit r intervals with r/√N→λ>0. As in the [shared-read reduction](https://github.com/eliottcassidy2000/math/blob/a6d3469dd251ed77655103656c6072f051e61e77/research/gilbreath-overlapping-selector-availability-poisson-and-hubs.md), longer suffix failures are negligible for O(N) sides. The number J of omissions landing in the core tends to Poisson(μ), μ=aλ, by the hypergeometric factorial moments. Conditional on J=j, survival means that a uniform j-subset of the core is a clique of the complement of its pair graph. Hence if the finite complement clique proportions tend to t_j, then
\[
S=e^{-\mu}\sum_{j\ge0}\frac{\mu^j}{j!}t_j,\qquad t_0=t_1=1.
\]
Only fixed j need to converge, since the count J is tight. For a graphon description let W be the complementary adjacency kernel on a probability space, with constant degree q and t_j its clique densities. The conclusion below applies to any such limit; for finite regular cores the same proof works with sampling with replacement in the auxiliary clique counts, changing each fixed-j probability by O(j²/s_N). In particular a finite core with q_N→q obeys the bounds on all subsequential limits.

The universal bounds at fixed q>0 are
\[
L=e^{-\mu}(1+\mu+q\mu^2/2)\ \le S\le\
U=e^{-\mu}\bigl(1+(e^{q\mu}-1)/q\bigr).
\]
Indeed t_2=q and all t_j are nonnegative. For the upper bound, keep only the j−1 edges of a rooted star in the complementary clique test, giving t_j≤q^(j−1). At q=1/2 the lower bound is attained by a complementary balanced complete bipartite graph (pair graph two cliques), and the upper bound by a complementary union of two equal cliques (pair graph complete bipartite). Taking a=2 gives precisely Euler's two limiting formulas. Deleting a perfect matching from the latter pair graph does not change its limit. For q≤1/2 the lower bound is also sharp in graphons (use a balanced bipartite kernel with cross weight 2q); the upper bound is attained whenever 1/q is an integer by a union of equal-mass cliques.

## Triangle deficit controls both gaps

Write t=t_3. For j≥3, keep a complementary triangle through the root and keep only its root edges to the remaining j−3 vertices. This gives t_j≤q^(j−3)t. Conversely the gap between the star test and the clique test means at least one edge between two leaves failed. Use the union bound over leaf pairs and retain the other root edges to obtain
\[
0\le q^{j-1}-t_j\le \binom{j-1}{2}q^{j-3}(q^2-t).
\]
Consequently, with c=e^(−μ) μ³/6,
\[
ct\le S-L\le c e^{q\mu}t,\qquad
c(q^2-t)\le U-S\le c e^{q\mu}(q^2-t).
\]
The lower inequalities simply keep the j=3 term. The upper inequalities follow by summing and using 1/j!≤1/(6(j−3)!) and binom(j−1,2)/j!≤1/(6(j−3)!). Thus a one-number supplement to the degree count does not give the exact probability in general, but does give matching control of every extremal gap. This is an actual triangle-deficit bound for a selector model, not a Hardy–Littlewood or prime-gap estimate.

At any positive μ, equality with L occurs exactly for complementary triangle density zero. Equality with U forces t=q². In the graphon case, for almost every root x, that equality forces W=1 almost everywhere on S_x×S_x, where S_x={y:W(x,y)>0}. Constant degree then gives measure(S_x)≤q from the degrees of points in S_x, and ≥q from the integral at x. So S_x has measure q, its inside is complete, and no edges leave it. Removing that clique and iterating gives only equal-mass cliques, and forces 1/q to be an integer. For q=1/2 the two-clique complementary maximizer is unique up to null sets and relabeling.

## Finite audit

Check both clique inequalities in all binary symmetric four-block half-regular kernels, at sizes three through seven (90 checks).

```js
const audit = ()=>{
let checked=0;
for(let mask=0;mask<1024;mask++){
 const W=Array.from({length:4},()=>Array(4).fill(0));let b=0;
 for(let i=0;i<4;i++)for(let j=i;j<4;j++)W[i][j]=W[j][i]=mask>>b++&1;
 if(W.some(r=>r.reduce((a,c)=>a+c)!==2))continue;
 function count(j){let n=0;function go(x){if(x.length===j){n++;return;}for(let i=0;i<4;i++)if(x.every(v=>W[v][i]))go(x.concat(i));}go([]);return n/4**j;}
 const t=count(3);
 for(let j=3;j<=7;j++){const a=count(j),q=.5;if(a>q**(j-3)*t||q**(j-1)-a> (j-1)*(j-2)/2*q**(j-3)*(q*q-t))throw Error([mask,j]);checked++;}
}
return checked;
};
if(audit()!==90)throw Error('core tally');
```

Archive draws: [stripped omission crosses](https://github.com/eliottcassidy2000/math/blob/0b80b06763dbf1d264ac0badd81858f8aaece484/research/erdos600-wide-omitted-crosses-sharp-three-pair-gap.md) make overlapping named pairs decisive, [ordered-ray Collatz interpolation](https://github.com/eliottcassidy2000/math/blob/863a78552b42c0887213140a3d3accc4fb2ad81a/research/collatz-exotic-smoothing-ordered-ray-forces-horseshoes-plane-faithful.md) separates a coarse encoding from stronger claims about its realizations, and [Gevrey-height regularity](https://github.com/eliottcassidy2000/math/blob/94193651aa711c7529931966d1c4327308c0710f/research/collatz-reciprocal-certificate-gevrey-all-orders-and-tameness.md) illustrates a quantitative approach to an extremal boundary that is not itself an existence theorem in the original problem.
