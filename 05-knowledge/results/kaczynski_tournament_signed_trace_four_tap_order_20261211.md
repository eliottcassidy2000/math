# Four adjacent averages are necessary and sufficient to expose the odd trace bulk

Euler's marked trace distinguishes two odd-walk cases. If M=binom(n,2) is even, the two spectral ends cancel on the same folded degrees. If M and L are both odd, the identity gives an alternating folded binomial saddle; its signed total is tiny, but its absolute mass is about n² times the transposition signal. We can now recover the transposition bulk with a sharp finite filter.

Consider odd M and L at a bounded offset t from the odd critical center. Fold the spectrum at M/2, discard degrees below K=ceil(log^4 n), and denote this signed measure by mu_n in the normalization Delta/(2M^L). Write p=z/(1+z), b=binom(n-2,2), sigma=sqrt(Mp(1-p)), B=binom(n,2)W(b)/n!. Let H be a fixed probability kernel on consecutive integer shifts; let r be the order of its generating polynomial's zero at -1 (zero if it does not vanish).

* If r>=4, H*mu_n/B converges in l1 to Bin(b,p). In particular the signal becomes asymptotically a probability measure in total variation, with Gaussian fluctuations.
* If r<=3, its l1 norm diverges at rate comparable to n²/sigma^r. The positive transposition signal is swamped in total variation although the signed scalar profile is already stable.

Thus the *fourfold adjacent average* ((1+E)/2)^4, with weights (1,4,6,4,1)/16, is the unique fixed normalized filter of width at most four (maximum shift minus minimum shift) that works, up to translation. Fewer shifts cannot do this. Signed scalar summation was hiding exactly this local reporting cost. The claim concerns fixed kernels, not an optimization over n-dependent probes.

## Proof

Reuse the near-identity split and coefficient estimates in the two-center note. Far permutations contribute o(B) in l1 on degrees >=K, by the raised-odds unsigned tail (B is comparable to z³ at the chosen center). Among near-identity permutations, those other than identity and transpositions contribute O(n^-3 W(M)/n!)=o(B) absolutely: at most n^v of them move v vertices, each is at most (C/n²)^v times W(M), and v>=3. For M,L odd the folded identity term has multiplier +1 on odd k and -1 on even k. Its mass is exactly
```
(-1)^(k+1) binom(M,k) f(k)/n!,   f(k)=(1-2k/M)_+^L.
```
Discarding the tiny low head changes this by o(B). The transposition multiplier is one identically; its signed row differs from binom(b,k) f(k) by O(z+n z²) in relative l1. Indeed the negative singleton shifts one degree (cost <=z), and the remaining extra factors have length two. The tilted saddle then converges in relative l1 to B Bin(b,p). Any fixed finite smoothing changes this binomial law by o(1), by unimodality and the O(1/sigma) maximum atom bound.

It remains to estimate the filtered identity. Put H_M=sum_k binom(M,k) f(k), and let w_k=binom(M,k)f(k)/H_M. It is enough to show
```
||H*[(-1)^k w_k]||_1 = Theta_H(sigma^-r).
```
For the lower bound evaluate its Fourier transform at pi+1/sigma. The magnitude of the kernel there is asymptotic to a nonzero constant times sigma^-r. The remaining Fourier magnitude is asymptotic to exp(-1/2) by the binomial CLT and the relative l1 saddle approximation to w. The l1 norm dominates that Fourier magnitude.

For the upper bound factor out (1+E)^r from H. On an alternating sequence each factor becomes an ordinary finite difference on w. Thus it suffices to show ||difference^r w||_1=O(sigma^-r). Write w proportional to the binomial mass times g(k)=f(k)/z^k. Cut off g/g(Mp) smoothly in a window of radius 2 sqrt(n) log³ n around Mp, equal to one as a cutoff on the inner half. The removed weighted mass is exp(-Omega(log^5 n)) after normalization, hence harmless. Inside the window g/g(Mp)=1+o(1). Derivatives of its logarithm have magnitude O(log² n/n) at order one and O_j(u/M^(j-1)) at orders j>=2. These are O_j(sigma^-j), as are the cutoff derivatives. The derivatives (and fixed-step differences) of the smoothly cut off ratio are therefore O_j(sigma^-j).

The binomial mass itself has j-th difference l1 norm O_j(sigma^-j): split it into j independent binomial blocks of comparable sizes, apply one difference to each, and use unimodality and the maximum atom bound in each block. The finite-difference product rule with the cut-off ratio proves the required estimate. Consequently the leftover identity relative to B has norm Theta(n²/sigma^r), since H_M/(n! B)~2e^-4 n². Now sigma is asymptotic to sqrt(n log n); the ratio tends to zero for r>=4 and to infinity for r<=3. This proves both directions and the uniqueness at width four.

Archive prompts: four-anomaly punctured Walsh rigidity (1b5a0ca9), heat-kernel algebraicity (c3b3ab2e), and the shifted Lee–Yang circle for the Hadwiger–Nelson wheel (ca4a2a72). They suggest using the exact zero order at the alternating mode instead of an unsigned average.
