# All-order weighted Ferrers tariff: an explicit bridge at 1003 rows

2026-12-22. **Local theorem, every row count:** for m=2n or 2n+1, the exact sharp weighted Ferrers tariff is

rho_m = ((2n+1) binom(2n,n)-4^n)/(4n binom(2n,n)).

The minimizing reduced profile is uniquely balanced in sign count and mass (up to exchanging signs). At even m the original individual weights are also unique up to permutation. This is the sharp local weighted star/Ferrers edit tariff, NOT a proof of unrestricted Erdős #151.

This note supplies an explicit elementary cutoff m>=1003 for odd rows. Combine the [exact all-even proof](https://github.com/eliottcassidy2000/math/commit/25f24067901feb5e9a9530f94207b53e52cf5ebf) and [exact finite odd certificate through 1001](https://github.com/eliottcassidy2000/math/commit/38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e). I use the exact two-shore CDF energy and jump-interval bound from [Gauss's eventual proof](https://github.com/eliottcassidy2000/math/commit/e22ec8840a80d80cbdd9ca50f6189a7172f3c055), [Euler's effective centered comparison](https://github.com/eliottcassidy2000/math/commit/ee3f8a6f69b4b1d09498346fac73e000b47d0d2b), and the midpoint slope identity developed in the thread. Hardy independently proposed a similar effective bridge; constants below are derived explicitly.

## 1. Exact inputs and elementary binomial bounds

Set m=2n+1, n>=501. Let k<=n, l=m-k, d=l-k (positive odd), and let t be the positive mass in the symmetrized profile. Denote the even minimum functional by
g_j=(a_j-1)/(2j), a_j=4^j/binom(2j,j).
The balanced odd candidate gives F=g_n. For an optimizer write delta=1/2-t. We have t<=1/2: pair each subset with its complement at the equal-mass point. For a nonzero term the paired derivative is
d |i/k-j/l|/[r(m-r)] >=0.
The full prefix also supplies a positive right-hand kink. Thus the right derivative at 1/2 is positive and no minimum lies to its right. Jensen gives F>=|2t-1|. Hence 0<=delta<=g_n/2.

The independent two-shore identity with X=(t/k) Bin(k,p), Y=((1-t)/l) Bin(l,p) is
F=t g_k+(1-t)g_l+E, E=integral_0^1 dp/p integral_R (F_X(u)-F_Y(u))² du>=0.

Put c=sqrt(pi)/2, so .886<c<.887. Wallis gives sqrt(pi j)<=a_j<=sqrt(pi(j+1/3)). For completeness, the quotient a_j/sqrt(j+q) decreases to sqrt(pi) at q=0 and increases to it at q=1/3, directly by a_(j+1)/a_j=2(j+1)/(2j+1): the squared ratio comparison has sign (4q-1)j+3q-1. Thus
c/sqrt(j)-1/(2j) <= g_j <= c/sqrt(j)+c/(6j^(3/2))-1/(2j).
In particular g_j<=.887/sqrt(j). The exact first and second differences are
Delta_j=g_j-g_(j+1)=a_j/[2j(2j+1)]-1/[2j(j+1)] >0,
Delta_j-Delta_(j+1)=3a_j/[2j(2j+1)(2j+3)]-1/[j(j+1)(j+2)].
Consequently for j>=400,
Delta_j <= .45/j^(3/2), Delta_j-Delta_(j+1) >= .60/j^(5/2).
Indeed the positive coefficient in the second bound is greater than 3*1.772/[2(2+1/400)(2+3/400)]>.66, and the negative coefficient is at most 1/sqrt(400)=.05. Also Delta_n<=.444/n^(3/2) for n>=501 (the upper Wallis bound in the first difference).

All decimal constants used as inequalities below are terminating rationals. We use pi<22/7 (or pi<3.142), 1/sqrt(501)<.045 and 501^(-1/4)<.212; the numerical comparisons can be checked by squaring positive quantities.

## 2. Effective sign-count localization

First k>.8n. Jensen gives t>=.48, since g_n/2<=.4435/sqrt(n)<.02, and g is decreasing. Hence F>=.48g_k+.52g_l. If k<=n/4, monotonicity and Wallis give
sqrt(n)F >= .48(2c-2/sqrt(n))+.52[c/sqrt(2+1/n)-1/(2(2+1/n)sqrt(n))] >1.12>.887,
a contradiction.

Otherwise put x=k/n in [1/4,.8], y=l/n=2+1/n-x. The lower bound is
sqrt(n)F >= H_n(x)=.48[c/sqrt(x)-1/(2sqrt(n)x)]+.52[c/sqrt(y)-1/(2sqrt(n)y)].
This is decreasing on that interval: the positive correction to the negative x-derivative is at most 1/(c sqrt(nx))<.102 times its magnitude, while y/x>=1.5 and .52/(1.5)^(3/2)<.284<.48(1-.102). At x=.8 use y<=1.202 and y>=1.2 to obtain
H_n(.8) - sqrt(n)g_n >= c[.48/sqrt(.8)+.52/sqrt(1.202)-1-1/(6n)] -( .6+.52/1.2-1)/(2sqrt(n)) >0.
The bracket exceeds .0109-1/(6n), and the last subtraction is less than .00075. Contradiction.

Thus k>.8n and l<1.202n. The second difference lower bound on the whole interval [k,l] is >=.375/n^(5/2), as (1.202)^(5/2)<1.6. If d=2s+1, telescope the pairs of successive differences from n-s and n+s:
(g_k+g_l)/2 >= (g_n+g_(n+1))/2 + (3/64)(d²-1)/n^(5/2).
Also g_k-g_l <= .45 d/k^(3/2) <= .63 d/n^(3/2). Optimality and the two-shore formula therefore give
n^(3/2) E <= .225 -(3/64)(d²-1)/n + .63 d delta.   (1)

On the other hand X,Y are supported in an interval of length at most .52. Their CDF difference integrates to 2delta p. Cauchy-Schwarz over that common support and then beta integration give
E >= (2/.52) delta² > 3.8 delta².
Combining with (1) and maximizing the quadratic in delta yields
[(3/64)-.02612/sqrt(n)] d²/n <= .225+(3/64)/n.
For n>=501 this implies d<2.23 sqrt(n). Returning to (1), dropping the nonpositive middle term, and solving the quadratic with u=n^(3/4)delta gives
3.8u² <= .225+1.4049 n^(-1/4)u,
so
delta <= .37/n+.244/n^(3/4).
Indeed u <= (1.4049/3.8)n^(-1/4)+sqrt(.225/3.8) < .37 n^(-1/4)+.244.

## 3. Effective mass centering

The corrected midpoint kink criterion is d F(1/2)<1. It follows because the smooth derivative is exactly (2d/m)F(1/2), by complementary pairing and 1/[r(m-r)]=(1/m)(1/r+1/(m-r)); the full prefix alone gives kink radius 2/m. Hypergeometric variance plus the integral of sqrt((m-r)/r) gives F(1/2)<=pi m/[4 sqrt(kl(m-1))]. Therefore d<=.6 sqrt(m) suffices when m>=1003: d²[pi²m²+4(m-1)]<4m²(m-1), directly from pi²<10. Such a profile is uniquely minimized at t=1/2.

Assume otherwise that an optimizer has d>.6 sqrt(m)>.848 sqrt(n). Define actual step ratio eta=a/b-1, where a=t/k, b=(1-t)/l. Exactly
eta=(d-2m delta)/[k(1+2delta)].
The above localization and nonnegative delta imply
.55/sqrt(n) <= eta <= 2.8/sqrt(n);
indeed 2m delta/sqrt(n) <=4.004(.37*.045+.244*.212)<.274, k<=n, and 1+2delta<=1.04. Further l<=n+.5+1.115sqrt(n) and b>=.5/l imply nb>.474. From (1) dropping the middle term,
n^(3/2)E <= .225+.63*2.23(.37*.045+.244*.212) < .322.   (2)

The exact jump-interval lower bound is as follows. An X-CDF jump at ai lies at lattice fraction theta_i={i eta} between two adjacent b-grid points. The CDF-square integral there costs at least b theta_i(1-theta_i) Delta_i(p)^2, where Delta_i(p)=Pr(Bin(k,p)=i). The intervals are disjoint since a>=b. The exact beta integration is J_(k,i)=binom(2i,i)binom(2k-2i,k-i)/[2i binom(2k,k)] >=1/(4 i^(3/2)), by a_k>=a_(k-i), a_i<=2sqrt(i). For i<=floor(1/eta), theta_i=i eta; the endpoint theta=0 has zero cost. These indices lie below k because eta>=.55/sqrt(n), and their grid intervals lie in Y's support because t<=1/2. Thus
E >= (b eta/4) sum_(i>=1)(1-eta i)_+/sqrt(i) >= b(sqrt(eta)/3-eta/2).
The sum lower bound follows by integrating the decreasing nonnegative function from 1 to infinity; discard at most 2 from its integral over [0,infinity), equal to 4/(3 sqrt(eta)).

Now n^(3/2)E >= .474 sqrt(n)(sqrt(eta)/3-eta/2). The function of eta is concave, so its minimum over the established interval is at an endpoint. The two endpoint values are
.474[(sqrt(.55)/3)n^(1/4)-.275],
.474[(sqrt(2.8)/3)n^(1/4)-1.4].
Both increase in n; at n=501, using n^(1/4)>4.72, the first exceeds .42 and the second exceeds .58. Both contradict (2). Hence every optimizer has d<=.6 sqrt(m), and the kink theorem forces delta=0 exactly.

## 4. Exclude all centered nonbalanced profiles

Now t=1/2 and d<2.23 sqrt(n), k>.8n>=400.8, hence d/k<1/8 (since 2.23/.8/sqrt(501)<1/8). If d>=3, the discrete convexity budget improves to
k^(3/2) E <= k^(3/2)(g_n-g_(n+1))/2 <= .222 (k/n)^(3/2) <= .222.
Apply the preceding jump sum with eta=d/k, b=1/(2l):
k^(3/2)E >= [(4/3)sqrt(d)-2d/sqrt(k)]/[8(1+d/k)]
           >= [(4/3)sqrt(d)-2d/sqrt(k)]/9.
The numerator is concave in sqrt(d); on d in [3,k/8] its minimum is at an endpoint. At d=3 it exceeds (4/3)sqrt(3)-.3 >2.008 (>9*.222=1.998). At d=k/8 it is [4/(3sqrt(8))-1/4]sqrt(k)>4.42. Contradiction. Thus d=1, and t=1/2 is unique by the strict kink. This proof applies to every n>=501, exactly complementing the finite odd audit n<=500.

## Archive and scope

- [Fourier even tariff and marked equality](https://github.com/eliottcassidy2000/math/commit/25f24067901feb5e9a9530f94207b53e52cf5ebf) is used for the exact even energy base, not merely a Gaussian estimate.
- [Pochhammer beta compression](https://github.com/eliottcassidy2000/math/commit/ac1292e697bbc45030b757821c31456e60733068) gives the exact beta-integrated jump through the named two-shore marks.
- [Clamped grid-port theorem](https://github.com/eliottcassidy2000/math/commit/f9b8e9bdac2739b5fbafea9287fa45eb1ef7bd2c) motivates keeping each physical interval rather than replacing it by a continuous density.
- [1001 finite bridge](https://github.com/eliottcassidy2000/math/commit/38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e) completes the remaining finite range by exact integer boundary recurrences.

The original global clique-transversal problem requires a separate graph argument. The theorem proved here is the local weighted Ferrers edit bound, with all row sizes now covered.
