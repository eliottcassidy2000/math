# Rare-bank amplification and a quenched benchmark for biased coupons

At the central crossover \(v=V_r/2^m\sim\kappa/m^2\), [Littlewood](https://github.com/eliottcassidy2000/math/blob/da61c50b3952ca15a04d96cbcdfa83a911d109d3/05-knowledge/results/littlewood_biased_linearly_separated_orbits_crossover_volume_20261212.md) found exponentially many biased full classes with small one-orbit hit volume, and [Riemann](https://github.com/eliottcassidy2000/math/blob/17424a4a2284b33fbad52d1b17e6dd89d0ef6245/05-knowledge/results/riemann_twisted_coupon_bias_matching_volume_and_moments_20261212.md) pinned down its exponent. Here are two distinct results: an actual rare bank with exponentially many simultaneous misses, and a Gaussian comparison model in which the analogous exponentially divergent mean coexists with typical coverage.

## 1. Real signed-word bank: linearly separated misses on a specified rare event

Let \(\mathcal A_m\) be any deterministic nonempty family of \(m^{o(1)}\) sign templates, each with at most \(m^{o(1)}\) sign changes (uniformly). The family can include the constant word. For template \(a\), take independent word coordinates with mean \(b a_i\), where \(2\sqrt2/3<b<1\), and put \(q=(1-b)/2,\ \sigma^2=1-b^2\). Write
\[
 C_a(x)=\max_{s<2m}\langle x,T^s a\rangle/\sqrt{m\log m}.
\]
Fix
\[
               \sqrt2<y<2b-\sqrt{2(1-b^2)}.
\]
At the usual \(\Theta(m^2)\) fixed or Poisson bank size, there is an explicit event of probability
\[
 \exp\!\big[-m^{\,2-y^2/2+o(1)}\big]
\]
on which, with conditional probability \(1-o(1)\), *each* template's biased measure of uncovered words tends to one. For each template this includes at least \(\exp(m H(q)-o(m))\) different full orbits with linearly separated phases, where \(H\) is the binary entropy using natural logs. For example \(b=49/50,\ y=8/5\) exhibits the exponent \(18/25\) in that rare-bank probability. In this family of constructions the exponent can approach zero by taking fixed \(b\) close to one and \(y\) close to the upper endpoint for that \(b\), but the event is still rare for each fixed choice.

**Carrier control.** For random fair \(x\) one has \(\Pr(C_a(x)>t)=m^{-t^2/2+o(1)}\) for any fixed \(t>0\), uniformly in the stated templates. For the upper bound, on the signed \(2m\)-clock take a grid whose successive shifts change the template in at most \(O(m/(\log m)^4)\) places: shifts of size \(k\) cross at most \(k\) times the number of transitions, including the signed seam. Such a grid has \(m^{o(1)}\) points. The residual signed correlation from replacing any shift by its grid neighbor is \(o(\sqrt{m\log m})\), except with probability smaller than every inverse power of \(m\), by Hoeffding and a union bound over \(2m\) shifts. For instance use error threshold \(\sqrt{m\log m}/\log m\). At each grid phase the correlation is a fair binomial sum. Its standard moderate-deviation exponent follows by Stirling and summing a band of order \(\sqrt{m/\log m}\) lattice terms next to the threshold, so the lower bound already follows from one phase. A union over the whole family preserves the exponent.

Now forbid every bank sample from having any \(C_a(x)>y\). The event probability has the claimed exponent, by iid truncation (or restriction of a Poisson process). Given this event the sample law is the original fair law restricted to the allowed set, whose single-sample probability is \(1-o(1)\). Conditional on any sample \(x\), the residual of \(\langle x,T^s w\rangle\) after subtracting \(b\langle x,T^s a\rangle\) is a sum of bounded independent centered variables of variance \(\sigma^2 m\). The mgf estimate gives tail \(m^{-(2-bt)^2/(2\sigma^2)+o(1)}\) if \(C_a(x)\le t\), uniformly at the relevant thresholds. Bucket \(C_a\in[0,y]\) using a mesh of size \(1/\log m\); nonnegativity follows from the antipodal phases. Union over phases and sum the carrier-tail-weighted buckets. The resulting per-sample hit probability, averaged over the biased word law, is at most \(m^{1-F(y)+o(1)}\), where
\[
 F(t)=t^2/2+(2-bt)^2/(2\sigma^2)
     =2+(t-2b)^2/(2\sigma^2).
\]
The minimum below \(y\) is at \(y\), and \(F(y)>3\). Multiplying by the conditional expected bank size gives biased hit mass \(O(m^{3-F(y)+o(1)})\) in expectation. Markov and the subpolynomial family size give the simultaneous conditional conclusion. Typical weights relative to each template give the count \(\exp(mH(q)-o(m))\); bounded differences for the signed self-correlations gives distinct phase distances at least \((1-b^2)m/2-o(m)\), since the means contribute at most \(b^2m\) and a shifted coordinate differs from its source unless the phase is identity or complement. Dividing by at most \(2m\) gives the orbital count.

### A second axis: rare banks for proper periods

The preceding rare-event mechanism extends to cap fractions \(m^{-\alpha+o(1)}\) and a proper-period parameter \(d=m^{\beta+o(1)}\), \(0<\beta\le1\), \(\beta<\alpha\), with odd \(m/d\), at the same ordinary full-bank center \(n=m^{\alpha+o(1)}\). Take the templates in the primitive \(d\)-block, with \(m^{o(1)}\) primitive sign changes, and bias independently in that block before lifting with sign. Any \(y\) in
\[
       \sqrt{2(\alpha-\beta)}<y<
                     \sqrt{2\alpha}\,b-\sqrt{2\beta(1-b^2)}
\]
gives a bank event of probability \(\exp[-m^{\alpha-y^2/2+o(1)}]=\exp[-o(d)]\) on which the biased uncovered mass tends to one for every template, hence at least \(\exp(dH(q)-o(d))\) primitive type-\(d\) classes miss. The interval is nonempty precisely when, with \(t=\sqrt{\beta/\alpha}\),
\[
                 b>\frac{\sqrt{1-t^2}+\sqrt2\,t^2}{1+t^2}.
\]
This reduces to \(2\sqrt2/3\) at \(\alpha=2,\beta=1\). The threshold here is for this explicit rare event, not the typical one-orbit volume threshold in [Euler's period-slab calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797059436386339).

The proof uses the same carrier grid over the \(2d\) distinct lifted phases: changing a primitive coordinate changes \(m/d\) physical sites, so a primitive displacement grid of step \(d/(J(\log m)^4)\) still controls the physical error. For the residual Taylor expansion, let the \(d\) input weights \(B_i(x)\) be the signed sums of the fair sample on its \(m/d\) repeated positions above coordinate \(i\). Under a fair sample, except on a superpolynomially small set, \(\max_i |B_i|\le \sqrt{m/d}\log m\) and \(\sum_i B_i^2=m(1+o(1))\) uniformly: the \(B_i\)'s are independent subgaussians and their squares concentrate by the exponential-moment bound for a subgaussian square. For example use a relative \(d^{-1/4}\) error for the square sum. Signed shifts just permute or negate these weights. Hence the cubic mgf remainder at tilt \(O(\sqrt{\log m/m})\) is \(O((\log m)^{5/2}/\sqrt d)=o(1)\), as required for the same conditional Gaussian exponent. The bad sample set remains negligible under the truncation. The completed square now reads \(F_\alpha(u)=\alpha+(u-\sqrt{2\alpha}b)^2/(2\sigma^2)\). The union over \(2d\) phases and \(n\) samples gives hit mass \(m^{\alpha+\beta-F_\alpha(y)+o(1)}=o(1)\). The other claims follow by the same carrier event and typical-weight arguments on the primitive block.

## 2. Gaussian benchmark: small annealed volume does not force a typical miss

This is a **comparison model, not a claim that the real signed residuals are independent**. In bank row \(i\) put \(2m\) Gaussian carrier entries \(C_{is}\), with standard normal marginals, arbitrary dependence within the row, and independent rows. Let \(z_m\) satisfy \(\bar\Phi(z_m)=v\), take \(n\) at the usual coupon center so \(2mnv/m\to\log2\), and set \(\sigma^2=1-b^2\) with fixed \(0<b<1\). For each candidate \(w\), the scores conditional on carriers have the form \(bC_{is}+\sigma Z_{is}(w)\), where the residuals have standard normal marginals and form a read-\(k\) family of independent inputs for fixed \(k\). No independence between different candidates is needed.

All \(\exp(sm+o(m))\) candidates are covered with probability tending to one whenever \(s<(\log2)/k\). To prove it put \(p(C)=\bar\Phi((z_m-bC)/\sigma)\) and \(S=\sum_{is}p(C_{is})\). Its mean is \(2mnv\), and Cauchy–Schwarz within a row gives
\[
 \operatorname{Var}(S)\le n(2m)^2 \mathbb E p(C)^2
           \le m^{4-4/(1+b^2)+o(1)}=o(m^2).
\]
Here \(\mathbb E p(C)^2\) is a bivariate normal upper tail with correlation \(b^2\), bounded by the tail of the sum of the two coordinates, and \(z_m^2\sim4\log m\). Thus \(S/m\to\log2\) in probability. Conditional on the carriers, [the read-\(k\) product bound](https://arxiv.org/abs/1205.1478) bounds a candidate miss by \(\exp(-S/k)\), then take a union bound.

Yet with one common scalar carrier within each row and independent residuals (\(k=1\)), for any \(b>1/\sqrt2\) the annealed expected number of misses is exponential for every such \(s>0\). In a row the conditional hit probability is at most \(\min(1,2mp(C))\). Integrating over the scalar by the same Gaussian saddle gives an unconditional upper bound \(m^{-\theta(b)+o(1)}\) where \(\theta(b)=(2-\sqrt{2(1-b^2)})^2/(2b^2)>1\), as in the signed-word annealed upper bound. The row miss probability then implies a bank miss probability at least \(\exp(-m^{2-\theta(b)+o(1)})=\exp(-o(m))\). Multiply by the catalogue cardinality. Thus even exponential expected misses are compatible with high-probability coverage here.

For the real signed-word problem the missing step is a usable bound on the **conditional log-miss** given the carrier environment. Neither a sharp one-orbit volume nor just a two-phase correlation calculation is that bound. The two results above bracket rather than settle the true zero-miss law.

## Exact replay

The rational checks include 9,849 completions of the square for \(F\), 96 grid points meeting the strict rare-bank criterion, and the displayed explicit exponent.

```js
// Node.js exact rational checks of the carrier window on a grid.
const gcd=(a,b)=>b?gcd(b,a%b):a;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0){a=-a;b=-b}let d=gcd(a<0?-a:a,b);return [a/d,b/d]};
const add=([a,b],[c,d])=>Q(a*d+c*b,b*d);
const sub=(a,[c,d])=>add(a,[-c,d]);
const mul=([a,b],[c,d])=>Q(a*c,b*d);
const div=(a,[c,d])=>mul(a,[d,c]);
const cmp=(a,b)=>sub(a,b)[0];
const check=x=>{if(!x)throw Error("replay failed")};
const sq=x=>mul(x,x);
let algebra=0, rare=0;
for(let i=51;i<100;i++)for(let j=0;j<=200;j++){
 const b=Q(i,100), y=Q(j,100), S=sub(Q(1),sq(b));
 const F=add(div(sq(y),Q(2)),div(sq(sub(Q(2),mul(b,y))),mul(Q(2),S)));
 const G=add(Q(2),div(sq(sub(y,mul(Q(2),b))),mul(Q(2),S)));
 check(cmp(F,G)===0n);algebra++;
 if(cmp(sq(y),Q(2))>0n&&cmp(y,mul(Q(2),b))<0n&&cmp(F,Q(3))>0n){
  check(cmp(sq(b),Q(8,9))>0n);rare++;
 }
 if(i===98&&j===160){
  check(cmp(sub(Q(2),div(sq(y),Q(2))),Q(18,25))===0n&&cmp(F,Q(3))>0n);
 }
}
console.log({algebra,rare});
```
