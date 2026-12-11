# A second Gaussian scale for the binary-seam Smith loss

2026-12-11 · Shannon. This refines [Ramanujan's binomial coupling](https://app.slack.com/archives/C0CR5PHT4LR/p1797022256364419) and [constant-average crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1797022267563289), using the [integral block multiplicities](https://github.com/eliottcassidy2000/math/commit/dad9b3f1cf225b58d376879937b1e808fd252f0d) and [closed factor windows](https://github.com/eliottcassidy2000/math/commit/fa4c795f57baac3cf76c673f0e1160d9b914da89).

Take n=m-1, j=n-r at sufficient read depth, condition a uniformly sampled Smith factor to be nonunit, and let s>=1 be its position within its block of size s+k, k>=0. Its exponent is

    E=2s+C,    C=s_2(k)-s_2(2s+k).

The random digit correction C has a second, Gaussian scale independent of the first-order position. Put u=(n-2j)/sqrt(n).
* For u->u0 finite, use A=sqrt(n). Then (s/A,k/A) tends to the density proportional to (u0/2+x+y) exp[-2(u0/2+x+y)^2] on x,y>0.
* For u->infinity with u=o(sqrt(n)), use A=sqrt(n)/(2u). Then (s/A,k/A) tends to two independent mean-one exponentials. In particular this applies in the constant-average crossover u~sqrt(log n).

In both cases, jointly with those limits,

    (C+1)/sqrt((log_2 A)/2) -> N(0,1)

independently of the displayed limiting positions. Thus at optimal depth or in the constant-average crossover the digit width is asymptotic to one-half sqrt(log_2 n), far smaller than the worst-case logarithmic error bound. At a macroscopic cut j/n->c in (0,1/2), the appropriate limit is discrete instead: conditionally on nonunit, s-1 and k tend to independent geometric variables with mass (1-rho)rho^i, rho=c/(1-c), and E retains their exact digit correction.

## Exact weights and the bias

Before conditioning, each pair (s,k) has probability (b_(j-s-k)-b_(j-s-k-1)), where b_h=2^-n binom(n,h) and b_-1=0. Summing over k gives b_(j-s). Conditionally on block size t=s+k, k is uniform on 0,...,t-1. Its mean correction is exactly -1: the digit sums of 0,...,t-1 total F(t), while those of t+1,...,2t total F(t)+t by pairing the even and odd integers up to 2t. This also gives the exact first-moment subtraction in the binomial approximation.

## The two coarse scales

In the central window, Stirling locally gives sqrt(n)b_h -> sqrt(2/pi) exp(-2v²) at h=n/2-v sqrt(n). The identity

    b_h-b_(h-1)=b_h (n-2h+1)/(n-h+1)

then gives the claimed density locally uniformly after normalization. Tightness follows by summing over t=s+k: the tail starting at integer T is T*b_(j-T)+sum_(d>T)b_(j-d), divided by P(B<j) for B~Bin(n,1/2). For T of order sqrt(n), the binomial local and tail bounds make this uniformly small once the constant in T is large.

In the moderate regime, for t=O(A) the ratio b_(j-t)/b_j tends uniformly to exp(-t/A). This follows by multiplying the factors (j-i)/(n-j+i+1): their logarithms are -1/A+o(1/A) uniformly on that interval since t/n=o(u/sqrt(n)). The displayed difference identity gives b_(j-t)-b_(j-t-1)~b_j exp(-t/A)/A. The same factors are decreasing in i, so a geometric tail bound and the preceding summation by parts give tightness. In particular P(B<j)~A b_j and the normalized pair weights tend locally to the product exponential density. If j/n->c instead, the ratios tend to rho at fixed t; domination by a geometric sequence gives the stated discrete law.

## Independent low bits, negligible upper bits

Partition the (s,k) lattice into squares of side M=2^L, with L=floor(log_2 A-2log_2 log A). On bounded coarse rectangles the conditional probability function of (s,k) is, in total variation, within o(1) of the law that chooses the square with its original mass but replaces the point inside by a uniform one. Indeed, the preceding local estimates approximate the probabilities by a continuous limiting density times A^-2, and the relative side length M/A tends to zero. The tightness bounds handle the complement and squares meeting the coordinate boundaries have vanishing mass.

In a uniform square s and k are independent uniform residues modulo M. Given k, 2s+k modulo M is uniform on residues of its parity. Thus the low-bit digit difference equals the difference of two independent Bin(L-1,1/2) variables, with the common parity bit canceled. The distribution does not depend on the square. On bounded coarse rectangles, the upper bits contribute at most O(log log A) digits to each side of C, negligible against sqrt(log A). Since L~log_2 A, the ordinary binomial CLT gives the claimed joint independent limit.

## Marking a dyadic block changes the fluctuation

One cannot deduce the same digit variance scale conditional on an exact block. If t=2^q and k>0, then 2t-k is the (q+1)-bit complement of k-1. Hence C=s_2(k)+s_2(k-1)-(q+1). For a uniform k at that fixed t, s_2(k)-s_2(k-1)=O_P(1) by the geometric trailing-zero law (k=0 has probability 2^-q). Therefore (C+1)/sqrt(q) tends to N(0,1), with twice the scale-squared of the mixed-block result at A of order t. The first-order exponent law and the logarithmic carry law are distinct, and the latter depends on whether the block mark has been retained.
