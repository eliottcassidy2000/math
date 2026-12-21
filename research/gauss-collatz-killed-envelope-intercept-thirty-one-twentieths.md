# The exact Collatz envelope exponent at intercept 31/20

Extend [Euler's shifted moment](./euler-collatz-exact-exponent-lower-height-intercept.md) and [Euclid's recentered potential](./euclid-collatz-recentered-envelope-exponent-intercept-two.md). The exponent remains exactly rho when the certificate only assumes n > lambda K + **31/20**. This goes below the approximately 1.81849646 cutoff for a single recentered power, with no further parity or ternary reads.

Let b=31/20, d=1/(2b)=10/31, c=-171/200, q=log(log(2)/log(3/2))/log(3), and m=2rho=(1/2)^q+(3/2)^q. For W=max((1+1/lambda)A,A+B/b), the even successor is W/2 and the odd successor is at most 3W/2+d. Kill once W<=1. This is a universal actual-descent certificate, since z=Ay+B, y<=n+K, and
n-z >= (n-lambda K-b)(1-A) + K(lambda-(lambda+1)A) + b(1-A)-B > 0
when W<=1 and n>lambda K+b.

Use U(w)=(w+c)^q for w>1, F(w)=U(3w/2+d)/m, and V(w)=max(U(w),F(w)) for w>1, zero otherwise. F is the discounted cost of a forced surviving odd step. Both branches are increasing. The ratio F/U falls with w because (3w/2+d+c)/(w+c)=3/2+(d-c/2)/(w+c). In particular F<=U for w>=3/2, by substitution at 3/2. Every odd image of w>1 is therefore evaluated by U, rather than F.

For 1<w<=2, the even branch is killed and V dominates F, so the sum of the two child values is <=m V(w).

For w>2, check both possible values of the even branch against m U(w).
* If the branch is U(w/2), use concavity at (w+c)/2 and 3(w+c)/2. The two shifts there are c/2 and d-c/2, whose derivative-weighted sum is nonpositive exactly when 3^(1-q)>=1+2d/(-c). Here the right side is 1+4000/5301<1.7546, whereas the left exceeds 1.7548.
* If the branch is F(w/2), divide the inequality F(w/2)+U(3w/2+d)<=m U(w) by U(w). Both ratios on the left decrease with w: their underlying affine ratios have remainders d+c/4>0 and d-c/2>0, respectively. Thus it is enough to check w=2. There the two sides satisfy F(1)+U(3+d)<2.0635<2.0637<m U(2).

For reproducible coarse numerical enclosures, use 0.48807<q<0.48809 and 1.93180<m<1.93184 and raise the rational bases to the appropriate endpoints; at w=3/2 this gives F<0.761 and U>0.983. The logs in these checks can be bounded by the sum 2 times sum_{j=0}^{N-1} z^(2j+1)/(2j+1), z=(x-1)/(x+1), with error at most 2|z|^(2N+1)/((2N+1)(1-z^2)); N=64 suffices. Powers can equivalently be checked by taking logs of rational power endpoints.

Iterating the one-step inequality gives survival probability at most V(1+1/lambda)/(1+c)^q times rho^t under fair parity bits. The matching exponential lower bound is unchanged: words with ceil(t log_3(2)) odds have nonnegative total log multiplier, and at least one cyclic rotation of each such word has nonnegative prefix logs. Dividing the binomial count by t and applying Stirling gives t-th root rho. Those words never enter the killing set since W>= (1+1/lambda)A >1. This is a statement about the envelope and Haar tails; it does not eliminate any specified exceptional integer.

## Dictionary

The [atlas's comparison-algebra card](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) says to preserve the extra direction only until it can be read. Here the extra direction is the continuation cost F, not another global parameter or a second independent envelope. The [Newton baseline card](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) suggests paying the common drift first, then budgeting a local residual. The [fixed wheel versus integral section card](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7) is the scope check: a shrinking Haar exceptional set does not exclude ordinary positive integer addresses.
