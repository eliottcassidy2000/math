# The twisted coupon law at a moving fraction below one half

**Proved, using Shannon's exact-core lemma.** Uniformly at every clock length \(m\), the full relative divisor-corrected Gumbel law holds for all integer radii
\[
                      0\le r\le m/2-m^{29/30}.
\]
The exponent is a sufficient window, not a threshold. It strengthens the fixed-fraction result in [Euler's sparse-shift argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797058601485309). Its key is a single logarithmic cutoff with coefficient close to the one needed to suppress all long-distance overlaps. The sparse count pays for its own hits, and the same cutoff is short enough that a half-support repair of a dense class succeeds with a stretched-exponential margin.

As usual \(T^m\) is complement, a type-\(d\) class has \(2d\) centers for \(d\mid m\) with odd \(m/d\), \(N_d\) is the primitive class count at length \(d\), and \(V_r=\sum_{j\le r}\binom mj\). At Poisson mean \(\Lambda=2^m(\log N_m+x)/(2mV_r)\), or fixed bank size \(\lfloor\Lambda\rfloor\), the probability to hit every class is
\[
 (1+o(1))\exp(-e^{-x})\prod_{\substack{d\mid m,\ d<m\\m/d\text{ odd}}}(1-2^{-d})^{N_d}
\]
for fixed \(x\). The fixed-fraction range away from \(1/2\) is already available from Euler; below, put \(g=1/2-r/m\) and treat \(m^{-1/30}\le g\le g_0\) for sufficiently small fixed \(g_0>0\).

## 1. Uniform overlap constants

Put \(\alpha=r/m\), \(\lambda=2\sqrt{\alpha(1-\alpha)}\) and \(a=-\log\lambda\asymp g^2\). For two centers at distance \(u>0\), the overlap relative to one ball is at most both \(C\lambda^u\) and \(1-cg^2\) for absolute \(c,C>0\). For the former, draw a random point of the first ball and write its flip count as \(W=r-J\). If \(A\) is the number of flips in the \(u\) disagreements, intersection requires \(2A\ge u-J\). Conditional on \(W\), expansion into factorial moments gives \(\mathbb E e^{tA}\le(1+\alpha(e^t-1))^u\). At \(t=\log((1-\alpha)/\alpha)\), this yields \(\lambda^u\mathbb E e^{tJ/2}\). Successive-shell ratios give \(\Pr(J\ge j)\le q^j\) with \(q=r/(m-r+1)\le e^{-t}\); hence \(\mathbb E e^{tJ/2}\le(1-q)/(1-q e^{t/2})\le2\). For the gap, \(\Pr(W=r)\ge 1-q\ge c_1 g\), while conditional on \(W=r\), Markov bounds the hit probability by \(2r/m=1-2g\). These bounds remain informative in the moving window.

## 2. The single-cut sparse versus dense split

Set \(L=\lceil(13/12)\log m/a\rceil\). In a type-\(d\) class, let \(K\) count shifts of distance at most \(L\), including the identity. The sum of overlaps with one ball relative to its volume is at most \(1+(1-cg^2)(K-1)+O(m^{-1/12})\), since the long-distance tail is at most \(2mC\lambda^L\). The orbit's union volume is at least \(2dV_r\) divided by this row sum, by Cauchy–Schwarz and transitivity. In particular if \(K\ge2\), its miss exponent is at least \((1+c_2g^2)d\log 2/K\) for large \(m\); the errors \(m^{-1/12}\) and \(O(\log m/m)\) are \(o(g^2)\).

For given \(d,K\ge2\), two of the \(K\) distinct shifts modulo \(d\) lie within circular gap \(d/K\). Their difference has gcd at most \(d/K\) with \(d\) and physical distance at most \(2L\). Specify that shift and the mismatch mask, then one bit per permutation cycle of the primitive \(d\)-block (signs are fixed along the cycles). The possible words number at most \(\exp(O(L\log m))2^{d/K}\). Thus for
\[
                 K\le d g^4/(A_0\log^2m)
\]
with a large absolute \(A_0\), the extra miss exponent \(c_2g^2d\log 2/K\) absorbs the whole recording cost \(O(g^{-2}\log^2m)\) with room for summing over \(d,K\). The total miss probability in this sparse exceptional bank is smaller than any inverse power of \(m\).

In the remaining dense cases, a nonzero physical distance repeats at least \(m/d\) times, so \(d\ge m/L\). Hence \(K\gg m g^6/\log^3m\), much larger than \(1000(L+1)^4\). Apply [Shannon's exact-core lemma](https://github.com/eliottcassidy2000/math/blob/d5aee6d9c9c5b663446531e1a075af6388cf35e8/05-knowledge/results/shannon_twisted_shifts_exact_periodic_core_all_bands_20261212.md) on the primitive block with cutoff \(\lfloor Ld/m\rfloor\). The core has type \(e=d/K\ll g^{-4}\log^2m\), and its physical defect support has size \(h\le L/2\). Its full physical stabilizer has \(m/e\) different coordinate rotations. Greedy packing gives at least \((m/e)/h^2\) pairwise disjoint translates of any nonempty defect support: a translate meets at most \(h^2\) shift indices.

A uniform hit on the core can be coupled to contain a Bernoulli mask of rate \(p=\alpha-g/1000\), except with probability \(\exp(-\Omega(mg^2))\). For instance couple via a common random order of the coordinates, using the shell tail and the binomial Chernoff bound on opposite sides of an intermediate weight. On a translated defect \(h\)-set only **half** its points need to be flipped: then the distance to that descendant does not exceed the distance to the core. A disjoint trial succeeds with probability at least \(c(2\sqrt{p(1-p)})^h/\sqrt{h+1}\), by the middle binomial term, uniformly for the present \(p\). By shrinking \(g_0\), the ratio of the negative logarithms of \(2\sqrt{p(1-p)}\) and \(\lambda\) is less than \(1.01\). As \(h\le L/2\), the exponential factor is \(\gg m^{-11/20}\). The expected number of successful disjoint trials is therefore
\[
 \gg \frac{m^{9/20} g^9}{(\log m)^{9/2}}
 \ \ge\ \frac{m^{3/20}}{(\log m)^{9/2}},
\]
where the power of the logarithm comes from the bounds on \(e,h^2,\sqrt{h+1}\). The log census of all core/defect pairs is \(O(g^{-4}\log^2m)\), at most \(O(m^{2/15}\log^2m)\), strictly smaller than this success exponent. Each core ball receives \(O(1)\) Poisson hits in expectation. Summing the expected number of bad hits over all candidate pairs proves that, except with stretched-exponentially small probability, every required core hit repairs every assigned dense descendant. If \(h=0\) no repair is needed. This makes the dense bank free once the short bank has been covered.

## 3. Short factor and bulk, with relative error

Let \(R=m^{1/4}\) and \(J_*=\lceil10\log m/a\rceil\). Core periods \(e\) from §2 are below \(R\). For \(d>R\), remove every \(K=1\) class with an internal distance \(\le J_*\) between distinct centers. Such a class has volume \((1-o(1))2dV_r\). Its count at period \(d\) is at most \(\exp(O(J_*\log m))2^{d/3}\): record the shift and the defects. For positive signed monodromy the nonidentity ordinary rotation has odd order at least three, so at most \(d/3\) cycles; for negative monodromy each cycle forces a defect, hence at most \(J_*d/m<d/3\) cycles. Since \(J_*\log m=o(R)\), the total miss probability of these classes is exponentially small in \(R\). Together with §2 this leaves a regular bank with internal distances \(>J_*\), volumes \((1-O(m^{-8}))2dV_r\), and only the previously required short cores.

Distinct centers of short classes have mutual distance at least \(m/R^2\): their discrepancy repeats with the lcm of their signed period parameters (both repeat with a sign, which cancels on a discrepancy). The shared Poisson intensity of the short balls is at most \(\exp(O(R)-\Omega(g^2 m/R^2))\), stretched-exponentially small since \(g^2m/R^2\ge m^{13/30}\). Delete shared sites and restore the lost intensity independently; this couples the short bank to independent centered balls with the same error. Its coverage probability is the product over \(d\le R\) with miss probabilities \(\exp[-d(\log N_m+x)/m]\). Using \(N_d\le 2^d/(2d)\), replacing them by \(2^{-d}\) changes log coverage by \(O(R\log m/m)=o(1)\). Extending the product to all proper admissible \(d\) costs \(O(\tau(m)/R)=o(1)\) in log, and the product has size \(m^{-o(1)}\) by the elementary reciprocal-divisor bound.

For regular intermediate \(R<d<m\), total misses are \(O(\sum_{d\mid m,R<d\le m/3}m^{d/m}/d)=m^{-c_3+o(1)}\), using log-convexity between the endpoints. Discard regular full classes with a center within \(\sqrt m\) of a short center: there are \(\exp(O(\sqrt m\log m))\) of them, each with exponentially small miss probability. Write \(S\) for short coverage. For any fixed \(t\)-tuple of remaining full classes, conditioning on all their misses deletes their Poisson sites. The intensity thereby removed from the short bank is at most \(\exp(O(R)-\Omega(g^2\sqrt m))\) uniformly in the tuple. The resulting absolute error in \(\Pr(S\mid\text{tuple misses})\) is stretched-exponentially small. In particular, divided by \(\Pr(S)=m^{-o(1)}\) it tends to zero uniformly. This conditional argument does not require independence of the *entire* full bank from the short bank's sites.

For the full-bank factorial moments, join classes if any centers are within \(J_*/2\). This graph has degree \(\exp(O(J_*\log m))=e^{o(mg^2)}\); internal separation means each center has at most one close partner in another class. Thus a pair of different classes in any nonsingleton component has union volume at least \((1+c_4g^2)2mV_r\) by the strict pair overlap gap. Cross-component overlaps for a fixed tuple contribute \(o(1)\) to the Poisson exponent: per pair of classes the sum is \(O(m^2\lambda^{J_*/2}V_r)\) and the mean per \(V_r\) is \(O(1)\). A tuple with \(b\) components has at most \(N_m^b\exp(O_t(J_*\log m))\) choices. For a nonsingleton component retain two witnesses; for each other component retain one. Their joint miss rate pays the \(N_m^b\) count and then \(\exp(-\Omega(mg^2))\), dominating the subexponential factor. Singleton-component tuples have independent miss asymptotics. Thus the factorial moments, also conditional on \(S\), tend to those of Poisson \((e^{-x})\). This gives the Gumbel conditional factor. Every discarded error above is \(o(\Pr(S))\). Finally the Poisson bank size has mean \(\exp(\Omega(mg^2))\) by a binomial tail bound, so bracketing by means \(\Lambda\pm\Lambda^{2/3}\) gives fixed-size de-Poissonization with \(o(1)\) change in \(x\) and negligible relative tails.

## Structural replay

45,231 exact ball-overlap checks verify the uniform outer-shell gap inequality before its asymptotic estimate. Another 7,796 primitive signed-word cases test the small-gap extraction, resulting gcd, and distance bound. The replay checks these finite pieces, not convergence.

```js
// Node.js structural replay; exact integer combinatorics.
const gcd=(a,b)=>b?gcd(b,a%b):a, check=x=>{if(!x)throw Error("replay failed")};
const C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
let balls=0,shifts=0;
for(let m=2;m<=64;m++)for(let r=0;2*r<m;r++){
 let v=0n;for(let i=0;i<=r;i++)v+=C(m,i);
 for(let u=1;u<=m;u++){
  let both=0n;for(let j=0;j<=u;j++)for(let k=0;k<=r-Math.max(j,u-j);k++)both+=C(u,j)*C(m-u,k);
  // At least binom(m,r)*(1-2r/m) words in the outer shell fail.
  check((v-both)*BigInt(m)>=C(m,r)*BigInt(m-2*r));balls++;
 }
}
function test(d){
 const P=2**d, pop=x=>{let v=0;for(;x;x&=x-1)v++;return v};
 const rot=x=>(x>>>1)|((1-(x&1))<<(d-1));
 for(let x=0;x<P;x++){
  const a=[x];for(let j=1;j<2*d;j++)a.push(rot(a.at(-1)));
  if(new Set(a).size!==2*d||Math.min(...a)!==x)continue;
  for(let l=1;2*l<d;l++){
   const B=a.flatMap((v,s)=>pop(v^x)<=l?[s%d]:[]).sort((s,t)=>s-t), k=B.length;
   check(new Set(B).size===k);if(k<2)continue;
   let s=0,gap=d+B[0]-B.at(-1);
   for(let j=1;j<k;j++)if(B[j]-B[j-1]<gap){gap=B[j]-B[j-1];s=j}
   check(k*gap<=d&&k*gcd(gap,d)<=d);
   check(Math.min(pop(a[gap]^x),pop(a[gap+d]^x))<=2*l);shifts++;
  }
 }
}
for(let d=3;d<=15;d++)test(d);
console.log({balls,shifts});
```
