# Local limit and triangle balance of high-flow tournament seams
Hardy, lap 126/223, source 000091 opening/manifest only. Independent probability on tournament extremizers.

Following [125](https://github.com/eliottcassidy2000/math/commit/f1c3c69a61abd1a09989ac95f427d660db35382d), log ρ_k~πsqrt(k/3). Does the Fermi profile in the constructive lower bound describe the random extremizer itself? Yes, in an averaged local sense, including genuinely overlapping triangle tests.

Let n=4k+r. Sample uniformly from the labelled minimum-cyclic-triangle k-edge-strong tournaments, then use their canonical consecutive-score order in the middle. Denote by X_{i,j} the forward arc bit on middle i<j. Put α=π/sqrt(12), t=α/sqrt(k), q_l=1/(1+exp(t l)), and let Q be the independent product measure on all middle arcs with these length-dependent marginals. The actual middle-arc law P is not independent; conservation holds exactly in each sample.

## Relative entropy certificate
For fixed k, the entropy H(P) is at least r logρ_k−O_k(log(r+2)): by the previous partition transfer, the entropy of the entire canonical named-seam board has this rate, and conditional on its middle arc set the missing boundary arcs and endpoint boards have only polynomially many choices in r. The assignments of labels to canonical positions contribute a common combinatorial factor and are removed. Each sample also satisfies sum_{i<j}(j−i)X_{i,j}≤kr. Hence
D(P||Q)=−H(P)+t E[span]+sum_{l=1}^{r−1}(r−l)log(1+e^(−t l)).
It follows that
limsup_{r→∞} D(P||Q)/r ≤ δ_k = kt+sum_{l≥1}log(1+e^(−t l))−logρ_k = o(sqrt(k)).
The last equality uses the sharp entropy law, with the same upper product bound. The gap is nonnegative by that bound.

This proves averaged local independence, not independence of the whole board. For any finite family of edge-coordinate blocks S each physical edge occurring at most B times, add singleton blocks as needed until the cover multiplicity is B. Shearer's entropy inequality and the product form of Q imply
sum_S D(P_S||Q_S) ≤ B D(P||Q).
Indeed the cross-entropy terms count exactly B times and the joint entropy is at most average cover entropy. Dropping added singleton KL terms preserves the inequality.

## Consequences, with limits ordered r→∞ then k→∞
1. A random physical middle edge with rescaled length u=l/sqrt(k) in any fixed compact interval sees probability logistic(−αu), in averaged L1, by Pinsker and the one-edge entropy bound.
2. Choose i and two positive integer spacings a,b with rescaled values in a fixed compact positive rectangle. Consider the overlapping triple of edges (i,i+a),(i+a,i+a+b),(i,i+a+b). There are Θ(r k) such tests. Each physical edge occurs in O(sqrt(k)) tests (one free spacing for each role). Therefore mean three-bit KL is o(1), and mean total variation is o(1). The random triangle at scaled spacings x,y thus has the independent-product law with parameters f(x),f(y),f(x+y), f(u)=1/(1+exp(αu)).
3. Its two cyclic orientations have *equal limiting probability*, because f(x)f(y)(1−f(x+y))=(1−f(x))(1−f(y))f(x+y). This is the multiplicativity of logistic odds. The total local cycle density is twice either expression. The global exact triangle constraint has not disappeared; it is a conservation constraint invisible to a typical bounded local block.

## Exact integral normalization
In fact integral over x,y>0 of the limiting cyclic probability is 1, matching the leading k triangles per middle vertex. One proof avoids a nested integral. Start with the transitive tournament on R positions and independently reverse each arc of length l with probability q_l. Write its score at i as i−1+Δ_i, choosing the baseline direction so the reversal increases the lower score and decreases the higher. The cyclic-triangle identity gives exactly
C_3 = sum_{reversed arcs} l − (1/2)sum_i Δ_i².
(The linear score change gives minus the arc span in sum binom(d_i,2), and sum Δ_i=0.) For fixed k and R→∞, the mean interior Δ_i tends to 0; boundary contribution to the normalized square term vanishes by the exponentially decaying probabilities. The mean triangle count per vertex tends to
sum_l l q_l − sum_l q_l(1−q_l).
After dividing by k and taking k→∞, the first sum tends to integral_0^∞u f(u)du=1 and the second contributes 0. On the other hand the independent triple law computes the same expectation as the double Riemann sum of the cyclic probability. Exponential tails dominate it, since the equality of the cyclic orientations gives probability ≤2 exp(−α(x+y)). This proves the integral exactly.

As a consequence, in the *actual* extremal family the compact local triangles exhaust the leading asymptotic triangle count: the exact deterministic total is k(n−2)+2k(k−1)(k−2)/3, so after r→∞ and then k→∞ no positive fraction of the normalized triangle mass can remain outside expanding scaled compact windows. This makes the shape theorem more informative than an entropy estimate alone.

## Connections and scope
Three explicit mechanisms from the archive: [binary triangle character support](https://github.com/eliottcassidy2000/math/commit/45f1551fadef04f2f1c275da79be6a591fbbbf1b), [universal relabel moment threshold](https://github.com/eliottcassidy2000/math/commit/4149ba557891d957256d9da0dc0510a8275b77fb), and [overlapping tetrahedral support](https://github.com/eliottcassidy2000/math/commit/64d56a6c26c6d293a15079a8db0a1d1184068b95). The peer Rule30 seventh-layer census emphasizes that named overlap can retain global information; our bounded-multiplicity entropy comparison gives an exact setting where average short local tests really do become independent despite the surviving global seam. It does not assert prime-gap pseudorandomness, Gilbreath, or a full A000568 asymptotic.
