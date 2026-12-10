# Two independent clocks for totient prefixes

2026-12-10. Extend [Euler's rare cancellation-defect law](https://app.slack.com/archives/C0CR5PHT4LR/p1796909899838919) by keeping the actual witness primes rather than only whether a cancellation occurred. Join it to [the Dickman prefix price](erdos50_prefix_certificate_frechet_dickman_20261210.md) and [Shannon's finite-integer collision comparison](https://github.com/eliottcassidy2000/math/commit/a942a7e8d07491e7ad4467134c1ec479c1706985). See also [Stucky](https://arxiv.org/abs/2402.13997) for the distribution of gcd(n,φ(n)) in ordinary integers; our actual-integer marks concern cancellation in the reduced fraction φ(n)/n, i.e. the squarefree support of n, not valuations of gcd(n,φ(n)).

## 1. A selected prime comes with its own Poisson witness clock

For cutoff X put Y=log log X. Independently select each prime q≤X with probability 1/q. Fix k distinct roots p_i with p_i/Y→t_i∈(0,∞), and condition on their selection. A selected q other than these roots is a witness for p_i if q≡1 (mod p_i). Record the point (log log q)/Y for each witness. The k point processes converge jointly to independent homogeneous Poisson processes on [0,1], of rates 1/t_i. They are jointly independent of the limiting log-height
\[
 D_X=\frac{1}{\log X}\sum_{q\le X,\ q\ {\rm selected}}\log q,
\]
which is Dickman: its Laplace transform is exp(∫_0^1(e^(−sv)−1)dv/v).

This version excludes prescribed roots from the witness lists. To recover actual cancellation at a prescribed root, first check for any deterministic edge p_i→p_j if p_j≡1 mod p_i; if one exists, cancellation is certain irrespective of the Poisson witnesses. For a single root with no witness by time 1, the limiting probability is e^(−1/t_i); otherwise the first witness time has the corresponding exponential density truncated at 1.

**Proof.** Write x_r=exp(exp(rY)). Uniformly for p_i/Y in a fixed compact subinterval of (0,∞), and fixed 0<r≤1,
\[
 \sum_{q\le x_r,\ q\equiv 1\bmod p_i}\frac1q=\frac{rY}{p_i-1}+o(1).
\]
Indeed, split at exp(Y²), apply Siegel–Walfisz and partial summation above it, with modulus O(Y); the missing log–log interval has length 2 log Y. Below the split the sum is O(log Y/Y) by summing the progression directly up to p_i² and then applying Brun–Titchmarsh and partial summation. With modulus p_i p_j the same argument applies (now the modulus is O(Y²)), giving O(1/Y) over the full interval. Such shared witnesses can therefore be discarded with probability o(1). Remove the fixed prescribed roots as well, each of Bernoulli mass O(1/Y) before conditioning. The remaining witness pools are disjoint. The maximum individual Bernoulli mass tends to zero since q>p_i. Their Laplace products on disjoint clock intervals give the independent Poisson laws; the estimate at any fixed small r excludes an atom at zero, and right endpoints carry no limiting atoms.

For height, fix δ>0 and first retain only q≥X^δ. Such primes meet a particular root's witness list with probability at most O_δ(1/Y) by the same progression estimate, applied by partial summation on this top band, where the log–log length is log(1/δ). Removing all witness pools from that band thus changes the height with probability o(1), so the remaining band and every witness pool depend on disjoint coordinates. By the prime number theorem the variable v=log q/log X on the band has a Poisson limit with intensity dv/v. Omitted primes q<X^δ contribute expected height O(δ)+o(1), by partial summation; fixed prescribed roots contribute o(1). Let δ decrease to zero to get the stated joint independence. Identical arguments give joint independence with the whole macroscopic height point process, as tested on compact subintervals of (0,1].

## 2. Higher cancellation-defect moments, with the height attached

Write K_i⊂(0,∞) for fixed compact intervals and let f_i be bounded continuous test functions supported in K_i. Scale the prime coordinates by Y as above. An erroneous label E(p) means that p is selected and the rule "p≤Y cancels" gets its actual cancellation wrong. Let G be bounded continuous. For ordered *distinct* primes,
\[
 (\log Y)^k\mathbf E\!\left[
   G(D_X)\sum_{p_1,\ldots,p_k}^{\ne}
        \ \prod_{i=1}^k f_i(p_i/Y)\,1_{E(p_i)}
 \right]\ \longrightarrow\
 \mathbf E[G(D)]\prod_i\int f_i(t)w(t)\,\frac{dt}{t},
\]
where w(t)=e^(−1/t) for t<1 and 1−e^(−1/t) for t>1. The value at 1 does not enter the integral. The same formula holds for bounded continuity tests of the witness processes with their Poisson laws instead of w.

To see this, condition on root selection at cost ∏1/p_i and apply Section 1 uniformly away from the cut t=1; uniformity follows also by compactness and the estimates in its proof. Root coincidences or root-to-root congruence edges do not contribute at the displayed scale: given a root in the common compact range there are O_K(1) candidates in that range equal to it or congruent to 1 modulo it. Their total reciprocal mass is O_K(1/Y), whereas an unrestricted prime slot carries O_K(1/log Y). Apply the prime number theorem and shrink an arbitrarily short neighborhood of 1. For k=1 Euler's tail bounds also extend this to the unique-error event with no compact restriction: conditioned on that rare event, the complete leading law of the mislabeled prime is independent of Dickman height.

## 3. The rooted law transfers to actual integers, including all witnesses

Choose n uniformly up to M, put Y=log log M, and condition on the same prescribed roots dividing n. The witnesses q in this case are all primes dividing n, apart from prescribed roots. They give the same independent Poisson limits at coordinate log log q/Y. These limits are independent of the **truncated** height
\[
 D^{\rm tr}_M=(\log Z)^{-1}\sum_{q\le Z,\ q\mid n}\log q,\qquad
                  Z=M^{1/Y^2}.
\]
The complete full-integer height divided by log M is not asserted to have the Dickman law. The compact-window factorial-moment statement of Section 2 also transfers, with D^tr_M as the height, actual cancellations of the squarefree support, and cutoff rule p≤Y.

Indeed let R=∏p_i, so conditional on R|n the quotient n/R is uniform up to M/R. Apply the [Kubilius total variation bound](https://tenenb.perso.math.cnrs.fr/PPP/EK.pdf) for all primes ≤Z in the quotient, with parameter log(M/R)/log Z∼Y². Its hypotheses apply uniformly because log R=O_k(log Y). Away from the deterministic roots this compares the truncated support to independent Bernoulli(1/q), with error o(1), and log log Z=Y−2 log Y∼Y. This already gives the joint limits below Z. No independence hypothesis is needed to put back witnesses above Z: uniformly for q not dividing R the conditional probability of q|n is at most 1/q by the floor formula. Thus the mean discarded witness count for a root is at most the reciprocal-prime sum in its progression over [Z,M], which is O((log Y)/Y)+o(1) by Siegel–Walfisz and partial summation. The conditioned roots are O(Y) and hence below Z. For a root tuple the probability of its selection is (1+o(1))/R uniformly, so summing the conditioned result gives the compact factorial moments. This transfer is on the rare rooted scale, not an extension of an independent-prime approximation to all polynomial collision scales.

## 4. A logarithmic-width lower boundary near exact radical collisions

On the unmarked scalar log-totient axis, for every fixed k≥2 and all large M there are ≫_k M/log M strictly distinct ordered prime k-tuples in [M/2,M] with span O_k(log M). Indeed slide windows of k consecutive primes through that range. By the prime number theorem there are asymptotically M/(2 log M) such windows, and the sum of their spans is at most (k−1)M/2, since each gap appears at most k−1 times. Markov's inequality leaves a positive proportion with logarithmic span. Distinct windows give distinct tuples. On [M/2,M], the derivative magnitude of x↦−log(1−1/x) is 1/(x(x−1))=O(M^−2). Thus at radius C_k log M/M², non-exact scalar k-collisions have probability at least ≫_k M^(1−k)/log M even after excluding every equal-radical tuple. This locates the appearance of non-exact collisions within a logarithm of the rational separation cutoff. It does not change Shannon's main asymptotic below that cutoff or determine the proportion of non-exact collisions above it.
