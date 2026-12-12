# The optimal-height / binary-partition ratio has a nonconstant periodic limit profile

The [odd-multiplicity partition dictionary](https://github.com/eliottcassidy2000/math/commit/b854e79c77b3f6d54abc4f0f8d368e46fbbe6814) gives H_(2^m)=A(2^m−1), where A is the cumulative count with zero-or-odd multiplicity at each binary part. Let B(N) be the ordinary binary partition count of N. Then

    H_(2^m)/B(2^m) = Q(m)+o(1),
    Q(s) = product_(j in Z) [1+exp(−s*2^j)−exp(−2s*2^j)].

Here Q(2s)=Q(s), and Q is genuinely nonconstant. In particular the ratio stays bounded above and below but has no limit, even along dyadic widths. The oscillation is tiny: sample phases s=1.125 and 1.5 give about 2.52157445 and 2.52155389. This parallels [the logarithmic oscillation in hub shell counts](https://github.com/eliottcassidy2000/math/commit/802cd19896ed67751399a03a82068f26a7a4328e), but here a complex zero of the product rules out flatness without a zeta nonvanishing argument.

## Tilt the two partition laws at the same point

Let F_B(z) be the ordinary partition series and F_A(z) the cumulative restricted one. They obey

    F_A(z)/F_B(z) = product_(j>=0) (1+z^(2^j)−z^(2^(j+1))).

For z=e^(−t), tilt each count by z^n and divide by the series. The ordinary tilted size S_B is a sum of independent 2^j G_j, where G_j is geometric on nonnegative integers with ratio r_j=e^(−t 2^j). The restricted size S_A has independent padding G_0 of step one, plus independent 2^j U_j on the binary parts. Here U_j is zero with probability (1−r_j²)/(1+r_j−r_j²); conditional on being positive it is 1+2G with G geometric of ratio r_j².

Write L=log_2(1/t). For the ordinary size, the mean is (L+O(1))/t and the variance is (L+O(1))/t². Each j with y_j=t 2^j<=1 contributes t^(-1)(1+O(y_j)) and t^(-2)(1+O(y_j)) respectively, and the large y_j tails are bounded after those normalizations. The ratio of the series shows the means differ by O(1/t) and the variances by O(1/t²): for f(y)=log(1+exp(−y)−exp(−2y)), both y f'(y) and y² f''(y) are O(y) at zero and decay exponentially at infinity, so each dyadic sum is bounded. In both models the sum of the individual third centered absolute moments is O(L/t³), by the geometric moments at y<=1 and exponential tails at y>1. Thus the centered sizes divided by their standard deviations obey the Lyapunov CLT.

## Local limit at the two target integers

Here the local limit needs control away from the origin, since many factors have dyadic lattice periods. For both models the statement is

    sigma * Pr(S=n) -> 1/sqrt(2*pi)  if (n−E S)/sigma -> 0,

as t decreases to zero, with sigma²~L/t². To prove it, use lattice Fourier inversion on [−pi,pi]. The geometric modulus at angle theta with ratio r is

    (1+4r sin²(theta/2)/(1−r)²)^(-1/2).

For |theta|<=tL, use all j with t 2^j<=L^(−2), of which there are L−O(log L). Their arguments (once doubled in the restricted conditional distribution) are at most 2/L. If |theta|<=t, each modulus is at most exp(−c(theta/t)²), with an absolute c>0. If t<=|theta|<=tL, each is at most a fixed rho<1. These estimates also hold for U_j: its zero atom has probability O(L^(−2)), and a convex combination of that atom with the geometric modulus preserves the respective bounds with possibly smaller c or larger rho. The central integral after scaling by sigma is therefore dominated by a Gaussian, and the annulus t<=|theta|<=tL contributes o(1/sigma). The pointwise CLT supplies the central limit of the integral.

For the remaining angles use just the step-one padding and U_0 for the restricted model, or G_0 and 2G_1 for the ordinary model. On [tL,pi] the product modulus is at most

    C (t/theta) [ t + min(1,t/dist(theta,pi*Z)) ].

The first bracket term pays for the optional zero atom (it is unnecessary in the ordinary case). On [tL,pi/2] the bound integrates to O(t/L+t² log(1/t)); on [pi/2,pi] it integrates to O(t² log(1/t)). Both are o(t/sqrt(L)). Negative angles are identical. This proves the asserted local limit, including the secondary lattice peak at pi.

## Saddle, coefficient ratio and nonconstancy

At N=2^m choose t so that E S_B=N, which exists uniquely by strict monotonicity. The mean formula gives tN=m−log_2 m+O(1), in particular t/(m 2^(−m)) -> 1. At this tilt S_A is within O(1/t) of N−1 in mean, which is o(sigma). The two local masses therefore have ratio 1+o(1), since their standard deviations have ratio 1+o(1). Undoing the tilt gives

    A(N−1)/B(N)
       = e^(−t) [F_A(e^(−t))/F_B(e^(−t))]
                   [Pr(S_A=N−1)/Pr(S_B=N)]
       = Q(m)+o(1).

The missing dyadic factors with negative j change the product at t by 1+O(t). Multiplicative periodicity and continuity then permit replacing t with m 2^(−m).

Finally Q extends to a holomorphic infinite product on Re(s)>0: the sums of the deviations from 1 converge locally uniformly at both ends of the index range. With phi=(1+sqrt(5))/2, its j=0 factor vanishes at s=log(phi)+i*pi, since exp(−s)=−1/phi. On the positive real line every factor is positive and the product is nonzero. The identity theorem rules out a constant positive-real profile. The fractional parts of log_2 m for integer m have every phase as a subsequential limit, by taking m near 2^k s at any fixed s in [1,2]. Thus the nonconstant profile persists even with the width itself restricted to powers of two.

Sample product evaluation (not used to prove nonconstancy):

```js
function Q(s){
 let z=0;
 for(let j=-60;j<=12;j++){
  const y=s*2**j;
  z+=Math.log1p(-Math.exp(-y)*Math.expm1(-y));
 }
 return Math.exp(z);
}
for(const s of [1,1.125,1.25,1.5,1.75,2])console.log(s,Q(s));

```
