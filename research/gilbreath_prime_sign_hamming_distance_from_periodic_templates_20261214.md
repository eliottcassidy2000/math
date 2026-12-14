# Prime-sign Hamming distance from periodic templates

An error-robust extension of the [anchored sign mismatch with compact spectral filter](https://github.com/eliottcassidy2000/math/blob/170169272f3a012b04ff6f5be20c6cb1aeaf0b86/research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md) and the [independent Gaussian proof](https://github.com/eliottcassidy2000/math/blob/f9fca12cac1bc2f8fff5ce18f7e8f3e9326a8a8f/research/gilbreath_unconditional_anchored_prime_mismatch_gaussian_centering_20261214.md). Start from the atlas's [first dyadic mismatch read](https://github.com/eliottcassidy2000/abstract-structures/blob/1c742eda66fcd91759c2c600b1e818e1452ed1a5/cards/marked-ray-escape/gilbreath-dyadic-shift-first-mismatch.md).

Let c_i=chi_4(p_i) on the odd primes, and let beta be the supremum of the real parts of the nontrivial zeros of L(s,chi_4). Fix A>1 and epsilon>0. For every sufficiently large integer Q, the Hamming distance between the first N=floor(Q^A) actual prime signs and **any** sign template of period Q (not necessarily repeating the first actual Q signs) exceeds Q^(A beta-epsilon). In particular it exceeds Q^(A/2-epsilon) without any assumption on zero locations. The threshold is not supplied numerically.

## Rank-norm bound with errors

Suppose a periodic competitor d_i has E<=Q^(A beta-epsilon) mismatches, and write m=(d_1+...+d_Q)/Q. Let S(n)=sum_{i<=n}c_i. At the far end N, the two sums differ by at most 2E, and the periodic sum differs from mN by at most 2Q. Since S(N)=o(N) by the fixed-modulus prime number theorem and E=o(N), we have m=o(1). This does not depend on estimates for the first Q ranks, where the mismatches might concentrate.

At any rank n<=N, write r=n mod Q. The repeated part of the template cancels exactly after centering by mn. Thus
\[
|S(n)-mn|\le 2E+\left|\sum_{i\le r}d_i-mr\right|.
\]
For r<=Q the template cumulative sum differs from S(r) by at most 2E, and |m|Q<=|S(Q)|+2E. The explicit-formula estimate |S(r)|=O_eta(Q^{beta+eta}) uniformly for r<=Q is the one in the anchored mismatch proof. Hence the rank discrepancy is O_eta(Q^{beta+eta}+E), uniformly to N.

## The same spectral filter now sees a corrupted tape

Choose u and lambda with
\[
1<u(1-\lambda)<u(1+\lambda)<A,\qquad
\beta u(1-\lambda)>A\beta-\epsilon.
\]
They exist by first choosing u<A sufficiently near A, then taking lambda small. Set a=u log Q. After partial summation on primes, the de-drifted theta race is bounded by O_eta((Q^{beta+eta}+E) log(2x)) for x<=N. Choose eta small. On |y-a|<=lambda a, the beta-normalized theta race consequently has a fixed exponential saving O(exp(-2 delta a)) for some delta>0 independent of Q. This is exactly the bound on the compact support required by the linked filter. The remaining hypotheses there were m=o(1) and a fixed Dirichlet character, not exact agreement of the words: when beta>1/2 isolate a Dirichlet zero with real part within delta of beta, suppress the shifted principal pole and neighbors, and use m=o(1) at a coincident zeta zero. At beta=1/2, retain the prime-square constant. The contradiction proves the claimed Hamming lower bound in either case.

## Direct shift comparisons of the signs

For the *sign* shift by Q let D be the number of i<=N-Q with c_i different from c_(i+Q). Repeat the first Q signs to make a template. A single forward disagreement in a residue class mod Q can cause at most ceil(N/Q) disagreements with the anchored template, by following that chain from its first element. Therefore
\[
D > Q^{A\beta-\epsilon}/\lceil N/Q\rceil.
\]
For 1<A<2 this is an unconditional polynomial lower bound on the number of disagreeing sign-shift positions, at least of order Q^{1-A/2-epsilon} for small epsilon. This is a stability theorem for square-class **prime labels**. It does not assert an equally large Hamming distance for the half-gap tape: a single erroneous adjacent difference can flip an entire later sign block. The existing exact half-gap blackout still transfers to exact sign periodicity with at most twice the period. No cutoff joining the finite height-five certificate to the unconditional asymptotic exclusion is supplied.


## Robustness after an arbitrary polynomially shorter initial segment

Fix also 0<=kappa<A. The same lower bound Q^(A beta-epsilon) holds uniformly for Hamming distance between a periodic sign template and the actual primes on ranks R+1,...,floor(Q^A), for any 0<=R<=Q^kappa. Thus one may discard all those initial ranks, which is stronger than charging them as Hamming errors. Compare [exact mismatches off the anchor](https://github.com/eliottcassidy2000/math/blob/04a6155d578700636ddfa31c9a8b3b4f024cadb7/research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md), which instead directly addresses half-gap shifts and no errors.

If the suffix has E<=Q^(A beta-epsilon) errors, the template mean is still o(1): compare actual and template sums on the suffix, use S(N)-S(R)=o(N), and E+Q=o(N). Repeat the rank estimate using R as origin. For any partial first period of length <=Q, the actual sum is O_eta(Q^(beta max(1,kappa)+eta)), from the same global bound for S at each of the two endpoints. The bound for |m|Q follows by comparing the full first period with its actual sum and at most E errors. Thus the suffix rank discrepancy after drift subtraction is O_eta(Q^(beta max(1,kappa)+eta)+E), uniformly through N.

Set x_0=p_R for R>0 (for R=0 take x_0 below 3). In the theta race subtract the exact constant K=theta(x_0,chi_4)-m theta_odd(x_0), so partial summation uses only primes after x_0. Choose the logarithmic window with u(1-lambda)>max(1,kappa,(A beta-epsilon)/beta) and u(1+lambda)<A. Its entire support lies above x_0, since p_R is O((R+2)log(R+2)), and the normalized *centered* theta race again has a fixed exponential saving. In the spectral test add one polynomial root at the shifted exponent -beta-i gamma_0. This removes K exactly (no magnitude estimate at all is needed), without killing the selected nontrivial zero or the normalized prime-square constant. The rest of the previous argument applies verbatim. It still concerns Hamming corruption of prime sign labels, not Hamming corruption of adjacent half-gap differences.
