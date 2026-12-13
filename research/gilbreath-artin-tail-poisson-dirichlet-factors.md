# Prime-factor partitions of the Artin-thinned reset shapes

Extend the [quantitative one/two-tail count](https://github.com/eliottcassidy2000/math/commit/570e1c10b8e2c866aa09acb7e0e1a9623540221d) and [its joint geometric/escape mark law](https://github.com/eliottcassidy2000/abstract-structures/commit/fd5b22b1a1e25f1f63ff410458449c1df66696cf). Work under the same Hooley GRH hypothesis. Let A be the density of the Artin primes for 2 and rho=1−A. Write PD(rho) for a decreasing random partition obtained by ranking stick-break sizes with independent Beta(1,rho) fractions of the successive remaining sticks. This is a law of admissible *shapes*, not of actual prime packets.

The penultimate and terminal marks are the positive odd numbers v=2u−1 and w=z+4u−2, with negligible endpoint exceptions. Rank their prime factors including multiplicity and divide logs by log v and log w respectively. The joint limit is as follows:

* The factors of v tend to PD(rho), independent of the normalized shape (x,y), the terminal escape mark Theta, and the terminal factors after conditioning as below.
* No escaped Artin prime (Theta=0): terminal factors also tend to an independent PD(rho).
* One escaped Artin prime (1<Theta<2): it is the largest terminal factor, of normalized mass Theta/2. The remaining terminal factors are an independent PD(rho) scaled by 1−Theta/2. The new partitions are independent of (x,y) conditional on Theta.

The escape mark is the one in the joint-law card: atom 2^(-A)/B at zero, and density A(2−t)^(-A)/(t B) for 1<t<2, where B=2^(-A)+A I and I=integral_1^2 (2−t)^(-A)/t dt.

## A size-biased prime-factor lemma for this multiplicative subsemigroup

The method adapts the [size-biased proof of Billingsley's ordinary-integer law](https://www.statslab.cam.ac.uk/~grg1000/papers/jlms47-395.pdf). Let good primes mean odd and outside the Artin set. Their density is rho. The good integers (all prime factors good) have count F(X)~c X(log X)^(rho−1) by the earlier Wirsing calculation. Take one uniformly among good integers in any fixed [aX,bX] with 0<a<b. Sample its prime factors without replacement, by size proportional to their log; sample repeated prime factors individually. On a compact set of positive logarithmic sizes t_1,...,t_j with cumulative sum S_j<1, repetitions among these macroscopic factors can be neglected: numbers with a square divisor p² and p>=X^epsilon are O(X^(1−epsilon)), smaller than F(X).

For prescribed distinct factors p_i, their cofactor lies in the dilated interval [aX/product p_i,bX/product p_i], and remains good. The ratio of counts to the original count is
```
(1+o(1)) (1−S_j)^(rho−1) / product p_i,
```
uniformly on the compact set. The sequential size-bias probability contributes product_i [t_i/(1−S_(i−1))]. The good-prime reciprocal measure tends to rho dt/t on compact positive log-size windows, by partial summation from its prime density. Multiplying and summing yields joint density
```
rho^j (1−S_j)^(rho−1) / product_i (1−S_(i−1)).
```
Transform to remaining-stick fractions R_i=t_i/(1−S_(i−1)); the Jacobian cancels the denominator, leaving the product of rho(1−R_i)^(rho−1). It integrates to one, so compact-interior convergence also proves full finite-dimensional convergence without extra endpoint regularity. The expected remaining stick after j choices in the limit is (rho/(rho+1))^j; use this and bounded convergence for the first j weights to make the tail small uniformly. Ranking is continuous in l¹ for nonnegative sequences, so the decreasing partitions converge. Uniformity for [a,b] on compact positive ranges and for large rescaled X follows from the same F asymptotic.

## Glue the prime-factor law to the geometric windows

For v in a fixed interior interval after normalization, the shapes contributing a P-prime above k are lower order, so use the good-integer lemma. For a rectangle in (x,y) inside the parabola, the v and w constraints separate. With no terminal escape, apply the lemma to w in its quadratic interval; with one escape q, apply it to the good cofactor w/q in its dilated interval. First restrict Theta to a compact subinterval of (1,2): the cofactor scales then tend to infinity uniformly and the conditional law has the stated independent limit, while q contributes the mass Theta/2. Remove compact restrictions using the already proved joint law and its endpoint bounds. Two terminal escapes, extra wheel vetoes and the geometric boundary have lower-order or vanishing limiting mass as in that card. This proves the joint partition statement.

## A concrete consequence: the largest terminal factor above half

Let L be the normalized log of the largest terminal factor. Above 1/2 there is at most one such part. The PD(rho) intensity there is rho(1−u)^(−A)/u du from the lemma (or its j=1 unweighted count). On the no-escape branch multiply by 2^(-A)/B. On the escape branch change variables Theta=2u; its density is A 2^(-A)(1−u)^(−A)/(uB). The two densities are proportional, with shares rho and A. Consequently
```
Prob(L>1/2) = I/B,
Prob(largest is Artin | L>1/2) = A.
```
More strongly the Artin mark and L are independent conditional on L>1/2. The cutoff changes the total geometry count, but a factor above the square-root scale retains the original prime-density split after conditioning on its size. This is an asymptotic factor law inside the shape menu; it supplies no occurrence estimate for prime tuples.


## Every fixed polynomial scale: independent Artin colors above the cutoff

The same argument combines with [the all-scale cutoff equation](https://github.com/eliottcassidy2000/math/commit/fe0cda224d333bc5d236af9dc2185c8b7bdc8f12). Consider odd n at scale X=k^theta (a fixed positive multiplicative window) and forbid only the Artin primes p<=k. Mark **every** prime factor q>k, using coordinates t=log q/log k. Suppose there are j such factors at coordinates t_i>1 with S=sum t_i<theta. On compact interior sets their unlabeled configuration and color labels have a common density factor, times
```
                product_i [ (A if Artin, rho otherwise) dt_i/t_i ].
```
Thus in the limit, conditional on the entire set of above-cutoff sizes, their Artin marks are independent Bernoulli(A). This statement is not asserted for below-cutoff factors, which are necessarily all good.

Here is a direct proof without an independence assumption. Repeated primes >k are negligible by the sum of X/p². Given the marked factors, the remaining cofactor is good and has no prime >k. Its scale is X/product q_i, with log scale (theta−S)log k. By the size-biased lemma its good-integer count is multiplied by the probability that the largest PD(rho) part is at most 1/(theta−S). This probability depends only on the total residual log-scale, not on which selected factors were Artin. It is continuous in positive thresholds, since individual size-biased masses are continuous and the largest is one of countably many such masses. The two prime selections on each compact size interval contribute reciprocal-prime densities A and rho respectively. Dividing by j! for unordered factors and normalizing yields the claim, since A+rho=1. To remove the compact restriction near S=theta, the cofactor is <=k^epsilon: count one of the selected large primes last with Chebyshev, bounding the contribution by
```
 O( X/log k * sum_(m<=k^epsilon) f(m)/m ) = O(epsilon^rho X/(log k)^A).
```
The other large primes contribute only a bounded product of reciprocal sums on [k,X], since theta is fixed and j<=floor(theta)+1. Near an individual t_i=1, first stay away from S=theta, then its bounded reciprocal-prime interval has vanishing mass. This controls all boundary limits. The same proof gives the residual PD(rho) partition conditioned to have largest part at most 1/(theta−S), independently of the selected colors. Thus the cutoff creates a constraint on the *small* factor partition, while the colors of the exposed large factors are asymptotically restored to their ambient density.


## In the large-exponent limit the whole factor partition returns to PD(1)

Take k→infinity at each fixed theta, then theta→infinity, in that order. For a fixed number of sampled large factors, now use u_i=log p_i/log X and write S_i=sum_(h<=i)u_h. In a compact region where every u_i>0 and S_j<1, all selected factors are above the wheel cutoff once theta is large enough. Dividing by their product leaves the same sifted cofactor problem at exponent theta(1−S_j). The factorial intensity is consequently
```
      [B(theta(1−S_j))/B(theta)] product_i du_i/u_i ,
```
using the positive leading coefficient B of the [all-scale equation](https://github.com/eliottcassidy2000/math/commit/fe0cda224d333bc5d236af9dc2185c8b7bdc8f12). This also follows by the fixed-theta integral argument above, now summing over any other above-cutoff factors. The compact uniformity follows by bounding the cofactor's small residual range with the same epsilon^rho estimate. Since B tends to a nonzero constant, the displayed ratio tends to one uniformly on each such compact region. Size-biasing cancels the u_i factors, leaving density product_i 1/(1−S_(i−1)), the stick-breaking law with independent uniform fractions. Its integral is one, so the finite-dimensional and l¹ tail argument from the lemma proves an iterated PD(1) limit. Any fixed number of the macroscopic sampled factors retain independent Bernoulli(A) Artin labels by the fixed-scale color result.

At fixed theta the count of Artin labels among above-cutoff factors is therefore the binomial thinning of the *total* above-cutoff count, conditional on the latter. In particular the count generating functions obey G_Artin(s)=G_all(rho+A s), complementing [the marked delay equation](https://github.com/eliottcassidy2000/abstract-structures/commit/d86208cc6b50cb54caa59a1f6c262ce2f3b80c8e). None of these iterated limits is uniform for theta growing alongside k.

## Weaker hypothesis for normalized laws: prime density alone

The GRH hypothesis is sufficient but stronger than needed here. Assume only that the relative prime density of the Artin set exists, say delta (necessarily 0<=delta<=1/2 by the mod-eight quadratic-character filter). No quantitative error or convergent Artin Mertens constant is required. For fixed positive alpha,beta the reciprocal prime count on (k^alpha,k^beta] is delta log(beta/alpha)+o(1), by partial summation of the prime density. Consequently P_A(k^theta)/P_A(k) tends to theta^(−delta), uniformly on compact positive theta intervals. By Wirsing,
```
 F(x) ~ [e^(gamma delta)/(2 Gamma(1−delta))] x P_A(x).
```
Use P_A(k), rather than a constant times (log k)^(−delta), as the common scale in the one- and two-gap asymptotics and in the cofactor integrals. Every normalized statement above then holds with A replaced by delta: the size-biased ratios and the Artin marks depend only on prime density. The endpoint error remains O(epsilon^(1−delta)) after taking k first; it follows from the same cofactor bound and the fixed-power ratio for P_A. In particular a density-zero Artin set would yield no escaped factor at any fixed polynomial scale and PD(1) factors, even if its reciprocal sum diverged and the overall passing fraction still tended to zero. A fixed power of log k with a fixed leading constant needs the stronger reciprocal-sum control, but the normalized factor/shape law does not.
