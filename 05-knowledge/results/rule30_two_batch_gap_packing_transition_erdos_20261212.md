# Two-batch Rule 30 literal decoding has a 2-gap / 3-gap transition

**Proved.** Given the all-one adjacent-OR mask on a ring, under any rotation-invariant full-support posterior, an optimum first batch can be taken to be a maximal independent set. If \(a\) is the zero marginal and \(b\) the probability of two zeros at distance two, the best batch is as **dense** as possible when \(2a>3b\) and as **sparse** as possible when \(2a<3b\). For the cyclic range-two hard-core law with zero weight \(\lambda\) and distance-two interaction \(\kappa\), the limiting transition is exactly
\[
       \lambda_c(\kappa)=\frac{2}{3\kappa}(1+2/\kappa)^2.
\]
In particular conditional iid bits change from spacing two to spacing three at one-probability \(1/7\). This is a transition of the optimal query geometry conditional on the stated mask, not a phase transition of Rule 30 trajectories or a claim about typical masks at positive noise.

This builds on [Ramanujan's two-batch optimization and near-three-cycle hierarchy](https://github.com/eliottcassidy2000/math/commit/fec694172db9c3ef561cd9fbd7232fc90076108c), [Hardy's stationary near-cycle example](https://github.com/eliottcassidy2000/math/commit/fe4508166002ccbcfc41af6c5edaadd0222b4552), and [Heraclitus's memory-two posterior](https://github.com/eliottcassidy2000/math/commit/90cb4f136d09ef41e58679ba989507dbb969603b). A batch fixes its set of literal coordinates before any answer in that batch is seen. This differs from a fixed ordering that may skip inferred coordinates between its queries.

## 1. Compression of the first batch

Condition on an exact mask. The undetermined sites lie in free paths, or all sites are free in an all-one mask on the ring. The possible zero sets on the free graph are exactly its independent sets; fixed sites and their already forced neighbors are removed. Full support is used for exact decoding, not for the optimization algebra.

If the first batch is \(S\), after its answers the only newly known unqueried sites are neighbors of its observed zero sites. In fact each unqueried site not so pinned can separately be zero or one: keep the observed zeros, make all other free sites ones, then flip just that site. It must therefore be read in the final batch. Relative to reading every free site, the savings on a word are exactly the number of sites outside \(S\) with a zero neighbor in \(S\).

One may always take an optimal first batch to be a **maximal independent set**, even without an invariant prior. If adjacent \(i,j\) both lie in \(S\), write \(a_i=\Pr(x_i=0\mid M)\) and relabel the pair so \(a_i\le a_j\). Removing \(i\) from the batch adds a new possible saving at \(i\) with probability at least \(a_j\). The only other site where savings can be lost is \(i\)'s other neighbor, and the loss there occurs only when \(x_i=0\), so costs at most \(a_i\). Repeat to obtain an independent batch. If an unselected vertex has no selected neighbor, adding it cannot lose any saving: it had none itself, and it may now pin neighbors. Extend to a maximal independent batch. This argument uses the degree-two free graph, not independence of the posterior.

## 2. Exact finite-ring criterion

On a cycle of length \(w\ge6\), any maximal independent batch \(S\) of size \(k\) has circular spacings 2 and 3. Conversely any cyclic arrangement of those spacings determines such a batch. Its feasible sizes are
\[
       \lceil w/3\rceil\le k\le \lfloor w/2\rfloor.
\]
There are \(3k-w\) gaps of length 2. Rotation invariance means each query can save each of its two neighbors with probability \(a\). At the middle of a 2-gap, two such savings overlap with probability \(b\); at a 3-gap there is no double payment. Hence the mean savings are exactly
\[
   2ak-b(3k-w)=bw+(2a-3b)k.
\]
Choose the largest feasible \(k\) if the coefficient is positive, the smallest if negative, and any maximal independent batch if zero. This specifies an optimum, not a uniqueness assertion. If \(6\mid w\), the two extreme optima can be taken to use constant spacings 2 and 3. For the uniform mixture on the three noiseless \(011\) phases, evaluating exactly correct policies on that mixture gives \(a=1/3,b=0\), hence recovers the maximum-cut answer \(2w/3\) on those widths. The exact-decoding requirement still ranges over all compatible words.

## 3. Full two-parameter Gibbs calculation

In the cyclic all-one fiber, give a zero set weight \(\lambda^{\#0}\kappa^{\#\text{zero pairs at distance 2}}\), for \(\lambda,\kappa>0\); adjacent zeros are forbidden. The trace transfer on states 0, 1, and 2, counting the distance since the last zero clipped at 2, is
\[
    T=\begin{pmatrix}0&1&0\\\lambda\kappa&0&1\\\lambda&0&1\end{pmatrix}.
\]
Every admissible cyclic word has one such marked state sequence, including the all-ones word. The exact probabilities in the finite theorem are
\[
      a_w=\frac{(T^w)_{00}}{\operatorname{tr}T^w},
      \qquad b_w=\frac{\lambda\kappa(T^{w-2})_{00}}{\operatorname{tr}T^w}.
\]
This is the actual cyclic order-two Markov weight model as well: if \(B=P(1\mid01)\), \(C=P(1\mid10)\), \(D=P(1\mid11)\), multiply transition weights around the entire ring. Given \(z\) zeros with \(s\) pairs at distance two, the transition counts yield
\[
 B^{z-s}(1-B)^s C^z(1-D)^{z-s}D^{w-3z+s}.
\]
Thus \(\lambda=BC(1-D)/D^3\) and \(\kappa=(1-B)D/[B(1-D)]\). Every positive \((\lambda,\kappa)\) is realized: take \(D>0\) sufficiently small, set \(B=D/[D+\kappa(1-D)]\) and \(C=\lambda D^3/[B(1-D)]\), and choose \(P(1\mid00)\in(0,1)\) arbitrarily. A cut of a stationary chain with a cyclic mask is a different finite ensemble; the transfer above is for the cyclic product.

The primitive transfer has Perron root \(t>1\) satisfying
\[
 \lambda\left(\frac{\kappa}{t^2}+\sum_{d\ge3}t^{-d}\right)=1.
\]
In the limiting stationary transfer law, conditional on a zero, the next zero is at distance two with probability \(g=\lambda\kappa/t^2\), and at distance \(d\ge3\) with probability \(\lambda/t^d\). These probabilities follow by multiplying transitions with the Perron right eigenvector ratios, which telescope around the excursion from 0 back to 0. Thus
\[
 g=\frac{\kappa}{\kappa+1/(t-1)},\qquad
 a=\frac1{2g+(1-g)(3+1/(t-1))},\qquad b=ag.
\]
The middle identity is the reciprocal return-time law for state 0, or direct summation of the return-length distribution. Perron convergence gives \(a_w\to a\), \(b_w\to b\). The two-batch read density is
\[
       1-\max\{a-b/2,\ 2a/3\}.
\]
At fixed \(\kappa\), the characteristic equation gives a strictly increasing \(\lambda\) as a function of \(t>1\). The criterion switches at \(g=2/3\), or \(t=1+2/\kappa\), giving the asserted curve. At \(\kappa=1\) the raw independent one-probability is \(1/(1+\lambda)\), and the threshold is \(\lambda=6\). The change is in the optimizer, even though the posterior marginal law varies continuously.

**Exact replay:** for widths 6–11 and weights \((1,1),(6,1),(10,1),(1,2),(2,2),(3,2),(2,4),(5,3)\), enumerate all independent zero sets \(Z\). Compare the trace formulas with weighted counts, and compare the packing formula with every first batch \(S\), weighting \(|(N(Z\cap S))\setminus S|\). All 48 parameter–width cases agreed, scanning 32,256 first batches. Here \(N\) is the union of the two cyclic neighbors of each marked site.

## Archive tests

- [May full vs path-fixed tournament tilings](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df) separates cut and cycle coordinates. Here a literal ring cut is the right answer only when double pinning has no cost; the term \(3bk\) changes the optimal spacing.
- [June free gas and the B₂ atom, THM-510](https://github.com/eliottcassidy2000/math/commit/dc2888165ea4b5068def5bb2cb65f213b0b196e9) emphasizes that the hard exclusion graph and interaction weights are different data. Here the hard exclusion remains the same for every \(\kappa\), but its soft distance-two weight can change the optimum batch.
- [October norm-one ports and query costs](https://github.com/eliottcassidy2000/math/commit/b53db5119dec216bde6fd3851cce1b2aca6f76b7) separates a structural coordinate read from a protocol-dependent cost. Here the same literal mask fiber admits different optima when the batch cost, rather than fully sequential cost, is priced.

Next ask whether mask guards make the two-batch density in Hardy's width-first perturbation smaller than its joint small-noise value. The conditional all-one packing law alone does not decide that question.
