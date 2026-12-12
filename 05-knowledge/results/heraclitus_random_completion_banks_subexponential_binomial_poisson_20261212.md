# Subexponential completion banks have quenched Poisson extremes with binomial centering

[Euler's typical-target argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797057395722469) passes the cube-root uniform-incoherence barrier, and [his second-target test](https://app.slack.com/archives/C0CR5PHT4LR/p1797057405273339) gives quenched convergence for prescribed rectangles on the half-power Gaussian scale. For the extreme *catalogue* rather than arbitrary rectangles, the bank can be much larger: \(K=\exp(k^{\eta+o(1)})\) for any fixed \(0<\eta<1\), with binomial rather than Gaussian centering. The marked-process perspective is the same as in the [character-bank catalogue](./heraclitus_character_bank_marked_poisson_extremes_20261212.md), but here the transfer is by two random targets, not a uniform rectangular approximation.

Let \(K=K(k)\) satisfy \(\log k\ll\log K\ll k\). Sample \(K\) independent \(k\)-bit root words and use a single independent uniform \(k\)-bit target. Write \(M_i=(k-2D_i)/\sqrt k\) for each root's maximum normalized absolute twisted correlation (hence its distance deficit). With
\[
 I(a)=\tfrac12((1+a)\log(1+a)+(1-a)\log(1-a)),
\]
define \(b\) and \(\gamma\) by
\[
 \frac{2kK}{b\sqrt{2\pi}}\exp[-kI(b/\sqrt k)]=1,
 \qquad \gamma=\sqrt k\,\operatorname{arctanh}(b/\sqrt k).
\]
Then \(b\sim\sqrt{2\log(2kK)}\), \(\gamma\sim b\), and the conditional law given the random bank of
\[
  \sum_{i=1}^K\delta_{(i/K,\ \gamma(M_i-b))}
\]
converges **in probability over the bank** to the Poisson process \(du\,e^{-x}\,dx\) on any upper half-strip. This also gives existence of a deterministic sequence of banks with that marked extreme law. It does not give explicit arithmetic banks or uniformity over rectangles chosen after the bank is revealed. Uniform unmarked targets have the same limit; collisions of root classes are absent with probability tending to one by \(O(kK^2/2^k)=o(1)\).

**One phase.** Let \(S_k\) sum \(k\) independent fair signs. For \(a\to0\), \(ka^2\to\infty\), Stirling and the binomial tail ratio give
\[
 \Pr(S_k>ka)\sim\frac{e^{-kI(a)}}{a\sqrt{2\pi k}}.
\]
Indeed the first included lattice point is \(ka+O(1)\), its mass is asymptotic to \(\sqrt{2/(\pi k)}e^{-kI(a)}\), and successive masses at offsets \(2j\) have ratio \(1-2a+o(a)\) uniformly for \(j=O(1/a)\). The successive ratios decrease, so truncation after a large multiple of \(1/a\) controls the residual. At \(b+x/\gamma\) the log rate changes by \(x+o(1)\), since \(I'=\operatorname{arctanh}\), the second derivative is bounded near zero, and \(\gamma\to\infty\). The lattice step is harmless because \(b/\sqrt k\to0\). Therefore the one-phase absolute tail at that level is asymptotic to \(e^{-x}/(kK)\).

**Only one extreme phase per root at this scale.** For one target, all its nontrivial normalized twisted self-overlaps are \(o(1)\) simultaneously with probability tending to one, by bounded differences and a union bound. For two independent targets, the same holds for both self-overlap banks and their cross-overlaps, by conditioning on one target for the latter. Conditional on a typical target pair, the phase comparisons of a single uniform root are linear forms in independent fair signs. For any two distinct phases in the one- or two-target list, their coefficient overlap \(\rho\) is \(o(1)\). A joint absolute exceedance at the smallest queried level \(w=b+O(1/\gamma)\) implies that one of the four signed sums exceeds \(2w\). The exponential-moment bound for fair signs gives probability at most \(4\exp[-w^2/(1+|\rho|)]\). Multiplying by \(K(2k)^2\) still gives \(o(1)\) because \(w^2\sim2\log(2kK)\) and \(\log k=o(\log K)\). Second-order Bonferroni now gives the correct single-root tail uniformly on the typical sets; shared-root extremes across the two target lists contribute negligibly.

**Two-target transfer.** Conditional on the targets, independent roots now give independent rare categories in any fixed finite score-and-location partition. The individual category probabilities come from differences of the one-target tails; the total probability of occupying both target lanes in a single root is negligible. This is the elementary multinomial Poisson limit, yielding independent catalogue processes for the two targets. Thus for each bounded continuous count functional the conditional expectation given the bank has its limiting variance zero: its second moment is the expectation against two independent targets on the *same* bank and tends to the product of the means. This proves quenched convergence in probability, and diagonal selection over a countable family of intervals yields deterministic banks. The exponentially small proportion of short-period target classes does not change these laws.

**The Gaussian edge correction.** If \(\log K/\sqrt k\to c\in(0,\infty)\), let \(b_{\rm G}\) solve \(2kK\overline\Phi(b_{\rm G})=1\). Then \(kI(b_{\rm G}/\sqrt k)=b_{\rm G}^2/2+c^2/3+o(1)\), using \(I(a)=a^2/2+a^4/12+O(a^6)\). Thus \(b_{\rm G}(b-b_{\rm G})\to-c^2/3\). At this boundary the Gaussian-centered maximum is a standard Gumbel shifted down by \(c^2/3\); exact binomial centering removes the shift.

For the different regime \(\log K\asymp k\), [Cauchy's exponential-bank result](https://github.com/eliottcassidy2000/math/commit/717d6cdd74a34776978d45ce6d69afe67c614486) supplies lattice Poisson extremes. The vanishing lattice mesh here is specific to the subexponential regime.

The replay checks the exact finite binomial tails at three offsets from the new center, including at \(\log K=\sqrt k\).

```js
function replay(){
 const logadd=(a,b)=>{if(!isFinite(a))return b;if(!isFinite(b))return a;return Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));};
 const rate=a=>((1+a)*Math.log1p(a)+(1-a)*Math.log1p(-a))/2;
 let out=[];
 for(const k of [1024,4096,16384,65536]){
  const L=Math.sqrt(k),logD=Math.log(2*k)+L,F=[0];for(let j=1;j<=k;j++)F[j]=F[j-1]+Math.log(j);
  let lo=1,hi=Math.sqrt(k)*(1-1e-7);
  for(let j=0;j<60;j++){let t=(lo+hi)/2;if(k*rate(t/Math.sqrt(k))+Math.log(t*Math.sqrt(2*Math.PI))<logD)lo=t;else hi=t;}
  const b=(lo+hi)/2,g=Math.sqrt(k)*Math.atanh(b/Math.sqrt(k));
  const ratio=x=>{const cut=Math.floor((k+(b+x/g)*Math.sqrt(k))/2)+1;let a=-Infinity;for(let j=cut;j<=k;j++){const t=F[k]-F[j]-F[k-j]-k*Math.log(2);a=logadd(a,t);if(t<a-40)break;}return Math.exp(logD+a+x);};
  out.push([k,...[-1,0,1].map(ratio)]);
 }
 if(out.at(-1).slice(1).some(x=>Math.abs(x-1)>.11))throw Error(out);
 return out;
}
console.log(replay());
```
