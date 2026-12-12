# Exact shell loss improves the moving near-half coupon window

For every fixed \(0<\beta<1/20\), the full relative divisor-corrected Gumbel coupon law holds uniformly at all clock lengths and all integer radii
\[
                    0\le r\le m/2-m^{1-\beta}.
\]
This improves the [single-cut \(29/30\) power](./gauss_twisted_coupon_moving_half_radius_single_cut_20261212.md) and uses [Weil's moving-gap comparison](https://github.com/eliottcassidy2000/math/blob/57eccd24e0f173eaf79fe25c543376288c74f97a/research/completion-coupon-polylogarithmic-gap-to-half-radius.md), [Euler's half-support repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797058557292579), and [Shannon's exact-core lemma](https://github.com/eliottcassidy2000/math/blob/d5aee6d9c9c5b663446531e1a075af6388cf35e8/05-knowledge/results/shannon_twisted_shifts_exact_periodic_core_all_bands_20261212.md). Both fixed-size and Poisson banks use the same center and short divisor product as before. The power is sufficient only.

Let \(\alpha=r/m\), \(g=1/2-\alpha\ge m^{-\beta}\), and \(a=-\log(2\sqrt{\alpha(1-\alpha)})\asymp g^2\) near half. It suffices to treat \(g\le g_0\) with \(g_0\) fixed and small. As in the earlier argument, the ball intersection at distance \(u>0\) is \(O(e^{-au}V_r)\), uniformly as \(g\to0\).

## 1. Exact monotonicity saves a whole factor of \(g\)

Write \(I_m(r,s,u)\) for the intersection cardinality of unequal-radius balls (radii \(r,s\)) whose centers are distance \(u\). To compare equal-radius intersections at \(u\) and \(u+1\), put the extra disagreement in the last coordinate. The difference is
\[
 I_{m-1}(r,r,u)+I_{m-1}(r-1,r-1,u)
     - I_{m-1}(r,r-1,u)-I_{m-1}(r-1,r,u)\ge0 .
\]
It counts points in both *exact* radius-\(r\) shells in the first \(m-1\) coordinates. Thus the largest nonidentity overlap comes at distance one, where slicing gives the lost mass exactly \(\binom{m-1}{r}\). Consequently every distinct-pair overlap fraction is at most
\[
 1-\binom{m-1}{r}/V_r\le 1-cg
\]
since the outer-shell fraction in \(m\) coordinates is at least \(1-r/(m-r+1)\), and \(\binom{m-1}{r}=(1-\alpha)\binom mr\). This is stronger than multiplying the outer-shell probability by a second \(O(g)\) Markov loss.

## 2. Two cutoffs, with the second used only for small multiplicities

Choose fixed \(\eta>0\) small, and use \(L=\lceil(1+\eta)\log m/a\rceil\) for dense repair and \(L'=\lceil2\log m/a\rceil\) as a backup for the sparse census. Let \(K,K'\) count shifts at those respective distances, including identity. For \(K\ge m^{1/8}\), overlaps beyond \(L\) cost at most \(O(m^{-\eta})=o(gK)\) in one row's overlap sum. For \(K<m^{1/8}\) and \(K'\le m^{1/2}\), the same tail costs \(O(m^{-1/2-\eta}+m^{-1})=o(g)\), by treating the bands \((L,L']\) and \((L',\infty)\) separately. In either case, when \(K\ge2\) the strict gap makes the miss exponent at least \((1+c_1g)d\log2/K\). This uses Cauchy–Schwarz on the \(2d\) center balls and the usual coupon center.

The exception \(K<m^{1/8}\), \(K'>m^{1/2}\) is cheap without repairing anything: the overlap row sum at the narrow cutoff is \(O(K)\), so the miss exponent is \(\gg d/K\). The word count from the wider cutoff is \(2^{d/K'}\exp(O(L'\log m))\) for given \(d,K'\): pick the two closest residues of the shifts modulo \(d\), record their difference and its defect set, then one bit per cycle. As there is a nontrivial close shift, \(d\ge m/L'\). Both \(d/K'\) and \(L'\log m\) are \(o(d/K)\); these words contribute superpolynomially small miss probability.

In the other cases the \(L\)-cutoff word count is \(2^{d/K}\exp(O(L\log m))\). Thus the sparse cases with \(2\le K\le d g^3/(A_0\log^2m)\) contribute superpolynomially small miss probability, taking \(A_0\) large: their spare exponent \(c_1g d/K\) pays the record. When \(K=1\), the union volume is already \((1-o(1))2dV_r\) directly from the narrow cutoff, as needed for the subsequent moderate-distance exclusion.

## 3. Dense repair without wasting a square-root factor at half

In all remaining dense cases \(K>d g^3/(A_0\log^2m)\) and \(d\ge m/L\). Thus \(K\gg m g^5/\log^3m\gg (L+1)^4\). Apply the exact-core lemma in the primitive block with physical cutoff \(L\) compressed by \(d/m\). The short period satisfies \(e=d/K=O(g^{-3}\log^2m)\), and the number of changed physical coordinates satisfies \(h\le L/2=O(g^{-2}\log m)\). The full physical stabilizer supplies \(\ge (m/e)/h^2\) disjoint translates of a nonempty defect support.

A Bernoulli mask of rate \(p=\alpha-\delta g\), with small fixed \(\delta>0\), couples below a uniform hit on the core except with probability \(\exp(-\Omega(mg^2))\), by the shell and binomial tails. Let \(\lambda_p=2\sqrt{p(1-p)}\). A half-support repair test succeeds with probability
\[
  \Pr(\mathrm{Bin}(h,p)\ge h/2)
   \gg \frac{\lambda_p^h}{1+(1/2-p)\sqrt h}
   \gg \frac{\lambda_p^h}{\sqrt{\log m}} .
\]
To prove the first estimate, start at the middle binomial term, at least \(c\lambda_p^h/\sqrt{h+1}\); then sum the next \(c'\min(\sqrt h,1/(1/2-p))\) terms, whose ratios to the middle term are bounded below by a constant (the logarithmic loss at offset \(j\) is \(O(j^2/h+(1/2-p)j)\)). The same estimate holds at bounded \(h\) by decreasing the constant. This extra near-middle mass matters: keeping only one central term would spend another power of \(g\) for no reason.

Choose \(\nu>0\) so small that \(10\beta<1/2-\nu\). Take \(\eta,\delta,g_0\) small enough to ensure \(\lambda_p^h\gg m^{-1/2-\nu}\), using \(h\le L/2\) and that \((-\log\lambda_p)/a\to(1+\delta)^2\) as \(g\to0\). The expected number of successes in the disjoint trials is then
\[
                 \gg m^{1/2-\nu}g^7/(\log m)^{9/2}.
\]
This dominates the entire log census \(O(e+h\log m)=O(g^{-3}\log^2m)\) by a polynomial factor. Thus a union bound over all cores and defects gives negligible failure, including Poisson hits on any core phase, each of which has bounded mean intensity. The \(h=0\) repair costs nothing.

## 4. Assembly and uniformity

Use the assembly in the [previous single-cut proof](./gauss_twisted_coupon_moving_half_radius_single_cut_20261212.md) with \(R=m^{1/4}\) short cutoff and \(J_*=\lceil10\log m/a\rceil\) for the regular bank. Explicitly: the longest repaired core satisfies \(e=o(R)\); \(J_*\log m=o(R)\) still makes the census of moderate internal distances harmless; short centers have separation at least \(m/R^2\) with \(g^2m/R^2\gg R\). The same inequality isolates the short conditional success probability from fixed full-orbit tuples after removing the subexponential set within \(\sqrt m\) of a short center. The pair-witness factorial-moment argument now has the stronger surplus \(\Omega(mg)\gg J_*\log m\). The regular volume error remains \(O(m^{-8})\), so the estimates for intermediate periods and the relative short divisor product are unchanged. The Poisson means continue to grow at least \(\exp(\Omega(mg^2))\), which makes fixed-size bracketing uniform. These inequalities hold for every specified fixed \(\beta<1/20\); constants may depend on it.

The finite replay checks 19,299 exact identities and monotonicity steps for the ball overlap. It is a check of the shell argument, not a finite proof of convergence.

```js
// Node.js exact checks of the shell identity and monotonicity.
const C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
const c=(n,r)=>{let v=0n;for(let j=0;j<=r;j++)v+=C(n,j);return v;};
function I(n,r,s,u){let v=0n;for(let j=0;j<=u;j++)v+=C(u,j)*c(n-u,Math.min(r-j,s-u+j));return v;}
const check=x=>{if(!x)throw Error("replay failed")};
let count=0;
for(let m=2;m<=48;m++)for(let r=0;2*r<m;r++){
 check(c(m,r)-I(m,r,r,1)===C(m-1,r));
 for(let u=0;u<m;u++){
  let diff=I(m,r,r,u)-I(m,r,r,u+1);
  check(diff===I(m-1,r,r,u)+I(m-1,r-1,r-1,u)-I(m-1,r-1,r,u)-I(m-1,r,r-1,u)&&diff>=0n);
  count++;
 }
}
console.log({count});
```
