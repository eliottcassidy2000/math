# Poisson threshold for adversarial erasures of random Veronese charts

2026-12-10. The [fixed-overhead random chart law](https://github.com/eliottcassidy2000/math/commit/d4bb633911b9eabb8fb00280ef207c18dd89f3f8) handles recovery with no erasures. Recovering after **any** fixed number of erasures requires a different, logarithmic overhead, with a Poisson rather than a nullity transition. This is a result about random evaluation banks, complementary to the [deterministic 60-chart pentagon bank](riemann_hodge_ternary_optimal_sparse_erasure_bank_20261210.md); it does not model an arithmetic process corrupting a surface.

Fix a finite field of size \(q\) and characteristic \(p\), a degree \(1\le d<p\), and an erasure count \(t\ge1\). Use homogeneous degree-\(d\) forms in \(r\) variables sampled at uniform projective positions, or total degree \(\le d\) sampled at uniform affine positions. Write \(D\) for the polynomial dimension, let \(n=D+s\) be the sample count, and let \(Z\) count **projective polynomial words** that evaluate nonzero at at most \(t\) positions. Assume \(r\to\infty\) and
\[
            \lambda_D=\frac{(q-1)^{t-1}}{t!}D^t q^{-s}\longrightarrow\lambda\in(0,\infty).
\]
Then \(Z\) converges in distribution to \(\operatorname{Poisson}(\lambda)\). With probability tending to one, every such word has support exactly \(t\) and any two such supports are disjoint. Therefore full recovery after **every** \(t\)-erasure set has limiting probability \(e^{-\lambda}\). In that window the number of *bad* deletion sets of size \(t\) is itself asymptotically Poisson, and each bad set leaves a one-dimensional kernel with probability tending to one. The same holds without replacement.

The threshold is \(s=t\log_q D+O(1)\); the integer \(s\) can give different subsequential limits according to \(\lambda_D\). A mixed guarantee for \(e\) erasures and \(c\) unknown errors uses \(t=e+2c\). Taking \(t=0\) in the Poisson claim would be incorrect: the fixed-overhead kernel law remembers all the lines in a single nullspace.

## Typical evaluation spaces

For the projective case randomize each representative by a nonzero scalar; this preserves *all* evaluation zero patterns and which sample coordinates are erased. Thus one may work with iid uniform nonzero vectors. Removing the zero vector from uniform affine sampling changes each pointwise probability by \(O(q^{-r})\).

As in the fixed-overhead proof, the family of polynomials with additive-character bias at least \(\epsilon=r^{-d-3}\), for any of the finitely many nontrivial characters, has cardinality \(q^{o(D)}\). For clarity, polarization via repeated Cauchy–Schwarz makes the analytic rank of the top-degree tensor \(O(\log r)\); [Janzer's polynomial partition-rank bound](https://arxiv.org/abs/1902.11207) then gives only \(q^{O(r^{d-1}(\log r)^{O(1)})}\) tensors, and lower-degree coefficients cost \(q^{O(r^{d-1})}\). The degree-one case follows directly (nonconstant linear forms have zero affine bias). Call these exceptional polynomials biased.

In a fixed \(k\)-dimensional space containing no nonzero biased polynomial, the \(k\)-vector of evaluations at a point has **every** outcome with probability \(q^{-k}(1+O_k(\epsilon+q^{-r}))\), by character orthogonality. Hence every full array of \(n\) evaluations has a probability differing by a uniform factor \(1+o(1)\) from the iid model. This multiplicative error is important because the low-weight events are very rare.

For a space of dimension \(k\) in which the biased words span a subspace of dimension \(j\ge1\), the one-sample probability of common zero is at most
\[
           q^{-(k-j)}\bigl(d/q+o(1)\bigr).
\]
Indeed Fourier terms outside the biased span cost \(O_k(\epsilon)\), while a nonzero polynomial inside the span vanishes on at most \(d/q\) of the affine points, up to the normalization error in the projective case. At most \(q^{(k-j)D+o(D)}\) such spaces exist: choose a biased basis for the small span, then extend arbitrarily. A fixed tuple of low words can leave only a bounded number of sample rows outside the common zero event. Multiplying the number of spaces by the resulting binomial loss in \(n\) and the exponential common-zero probability leaves \((d/q+o(1))^n q^{o(D)}\) times a polynomial, hence negligible. This also bounds exceptional contributions to every fixed factorial moment of \(Z\).

## Factorial moments and overlap

For an ordered \(k\)-tuple of independent polynomial lines in a typical space, the iid substitution gives probability
\[
     (1+o(1))\left[q^{-n}\sum_{j=0}^t\binom{n}{j}(q-1)^j\right]^k
\]
for all to be low. There are asymptotically \(q^{kD}/(q-1)^k\) such tuples. Their contribution tends to \(\lambda^k\).

Now take a dependent tuple of distinct projective lines of rank \(j<k\), and select a basis from the tuple. In a typical space, if every one of the \(j\) basis supports has size \(t\) and they are pairwise disjoint, every nonbasis line uses at least two basis words and has weight \(\ge2t>t\). This rules out the leading configuration. Otherwise the union of the basis supports has at most \(jt-1\) positions. There are only \(O(n^{jt-1})\) evaluation arrays with such small union when \(j,t\) are fixed. Thus, after summing over at most \(O(q^{jD})\) dependent tuples with rank \(j\), the contribution is
\[
            O(n^{jt-1}q^{-js})=O(D^{-1})
\]
in the critical window. The exceptional spaces were already handled. So all factorial moments converge to the Poisson ones.

The same argument for single low words with weight \(<t\) and for pairs with overlapping supports gives expected counts \(o(1)\). This proves the stronger description of the bad deletion sets. Repeated projective or affine sample points have probability \(O(n^2q^{-r})=o(1)\), allowing sampling without replacement. Finally monotonicity in \(n\) and the bounded-offset laws give probability tending to one above the window by a divergent additive amount, and zero below it by a divergent additive amount.

## Sharp margin for a punctured affine sampling region

The Poisson conclusion is uniform over arbitrary subsets \(S\subset\mathbb F_q^r\) of density \(\alpha\ge d/q+\delta_D\), with uniform sampling in \(S\), as soon as
\[
                              D\delta_D\longrightarrow\infty.
\]
The inverse-dimension margin is sharp in scale for uniform guarantees through the critical window.

First, the bounded sampling density \(g=1_S/\alpha\) still has only \(q^{o(D)}\) biased polynomial phases, at any inverse-polynomial threshold \(\epsilon\). Normalize \(g\) in \(L^2\) and put \(K=\|g\|_2\). Among phases with correlation \(\ge\epsilon/K\) with this unit vector, pack a maximal family with pairwise absolute correlation less than \(\eta=\epsilon^2/(2K^2)\). The Gram norm of \(N\) packed phases is at most \(1+(N-1)\eta\), whereas their correlations with the unit vector have squared sum at least \(N\epsilon^2/K^2\). Thus the packed family has at most \(2K^2/\epsilon^2\) members. Every other biased phase differs from some packed one by an ambient-biased phase at threshold \(\eta\). The same polarization count applies; union over the nontrivial characters. Since \(K\) is bounded, this proves the needed exceptional-word estimate for \(S\). Choose \(\epsilon\) with \(D^2\epsilon\to0\).

The second [Heijnen–Pellikaan affine Reed–Muller weight](https://ruudp.win.tue.nl/paper/29.pdf) says that any two independent degree-\(\le d\) polynomials have at most \((d-1)q^{r-1}+q^{r-2}\) common zeros. This is below \((d/q)q^r\) by a fixed fraction. Hence there is **at most one projective line** whose conditional nonzero probability in \(S\) is below a sufficiently small fixed \(\kappa>0\): two such lines would have a common zero set within \(S\) of size at least \((1-2\kappa)|S|\), contradicting the bound. A biased span of dimension two or more has its common-zero probability bounded away from one, as does any biased line other than that possible exceptional line. All such spaces contribute exponentially little by the preceding argument.

It remains to handle spaces whose entire biased span is the one exceptional line \(f_*\), if present. Its conditional nonzero probability satisfies \(\pi\ge\delta_D\), by Schwartz–Zippel. For a tuple of fixed size \(k\) spanning such a space of rank \(j\), select \(j-1\) tuple words independent modulo \(f_*\). Character expansion shows that their one-row evaluation vector, conditional on either status \(f_*=0\) or \(f_*\ne0\), has every outcome of probability \(q^{-(j-1)}(1+O_k(\epsilon/\min(\pi,1-\pi)))\): every term using a nonzero coefficient of a selected high word is outside the biased line, even after adding a multiple of \(f_*\). The conditioning error is multiplicatively \(1+o(1)\) over all rows since \(D\delta_D\to\infty\) and \(D^2\epsilon\to0\). If the full tuple is low, \(f_*\) can be nonzero on at most \(kt\) rows (it is a combination of the tuple). Thus the probability of such a tuple is at most
\[
 (1+o(1))\Pr(\operatorname{Bin}(n,\pi)\le kt)
          \left[q^{-n}\sum_{u=0}^t\binom{n}{u}(q-1)^u\right]^{j-1}.
\]
There are \(O(q^{(j-1)D})\) rank-\(j\) tuple choices with a fixed line in their span. In the critical window the bracket cancels this count, and the binomial probability tends to zero because \(n\pi\to\infty\). This closes every factorial moment and the support-overlap estimate uniformly in \(S\).

For sharpness take \(S\) to consist of \(d\) parallel affine hyperplanes and an arbitrary extra set of density \(\delta_D\) outside them. Their defining product has conditional nonzero probability \(\delta_D/(d/q+\delta_D)\). If \(D\delta_D\to0\) this word is invisible with high probability. If \(D\delta_D\to\theta<\infty\), its number of nonzeros tends to \(\operatorname{Poisson}(\theta q/d)\). Thus the probability of robust recovery cannot exceed \(\Pr(\operatorname{Poisson}(\theta q/d)>t)+o(1)\), which is strictly below one and rules out the unpunctured universal curve at sufficiently large fixed positive overhead offsets. No fit or assumption on the rest of the puncture is used.

## Finite check of the dependent-word deletion

The replay illustrates the precise support-union loss for a dependent triple \(a,b,a+b\) over \(\mathbb F_3\). The asymptotic threshold is proved by the moment argument, not fit to this small example.

```js
// Count pairs of ternary length 8, each of weight <=2, for which their
// nontrivial sum also has weight <=2. Compare with the leading disjoint case.
const n=8,t=2,words=[];
const wt=v=>v.reduce((a,x)=>a+(x!==0),0);
function scan(v){if(wt(v)>t)return;
 if(v.length===n){words.push(v);return;}
 for(let x=0;x<3;x++)scan(v.concat(x));
}
scan([]);
let event=0,leading=0;
for(const a of words)for(const b of words){
 const disjoint=a.every((x,i)=>x===0||b[i]===0), lead=disjoint&&wt(a)===t&&wt(b)===t;
 const c=a.map((x,i)=>(x+b[i])%3);
 if(lead){leading++;if(wt(c)!==4)throw Error("support cancellation");}
 if(wt(c)<=t){
  event++;
  if(a.filter((x,i)=>x!==0||b[i]!==0).length>=2*t)throw Error("full union");
 }
}
if(event!==4545||leading!==6720)throw Error([event,leading]);
console.log({event,leading});
```
