# Fixed-mass robust Jordan bank asymptotics: exact constant via synchronized local limit

Extend [Euler's Boltzmann synchronization law](https://github.com/eliottcassidy2000/math/blob/3f9fbb1d2628628b3222dc8221bd9719ab70e590/research/euler-jordan-robust-bank-equal-length-boltzmann-law.md) and [the marked colored-bank bijection](https://github.com/eliottcassidy2000/math/blob/8eb098afc4e9b376503362e8522b8503ec0d3707/research/hadamard-jordan-optimal-robust-bank-colored-partition-bijection.md). Let c=b+1>=4 be fixed (b distinct reads required per primitive interval). Write a_c(n) for the exact count of optimal bank/partition pairs at dimension n, summed over certificate lengths. Thus

    Z_c(q)=sum_{d>=0} (1+q^(d+1)) q^(c*d(d+1)/2)/(q;q)_d^c.

**Theorem.** As n tends to infinity, with fixed c>=4,

    a_c(n) ~ [3(c/12)^(c/4)/(2^(c/2+2)*sqrt(c))]
              * n^(-(c+2)/4) * exp(pi*sqrt(c*n/3)).

In the one-lie case b=3,c=4 this is particularly clean:

    a_4(n) ~ exp(2*pi*sqrt(n/3))/(32*n^(3/2)).

This is coefficientwise, not an inference from radial growth alone.

## Exact Boltzmann representation including the optional mark

Put q=e^(-epsilon), P(q)=product_{k>=1}(1+q^k), A=c*pi^2/12. For c independent strict partitions, let X_(j,k) be the independent indicators with probability p_k=q^k/(1+q^k); L_j=sum_k X_(j,k) and S=sum_{j,k} k X_(j,k). D_j=L_j-L_c (j<c). Deleting the staircase 1,...,d from a strict partition of length d gives the factor q^T_d/(q;q)_d. Equal length is exactly D=0. The coefficient of the unmarked term satisfies

    a_c^0(n) q^n/P(q)^c = Pr(S=n,D=0).

For the optional mark the weight is q^(d+1)=q^(L_c+1), so tilt ONLY color c: its X_(c,k) now has probability p_(k+1) and mass weight k+1; all other colors unchanged. Write S' for the new total mass excluding the external +1. The normalization is q P(q)^c/(1+q), since the shifted color product loses precisely factor (1+q). Hence

    a_c^1(n) q^n/P(q)^c = q/(1+q) Pr(S'=n-1,D=0)

under this shifted array. This avoids approximating q^d inside an unproved conditional rare event.

## Joint lattice local limit

For both arrays, as epsilon tends to zero,

    E S=A/epsilon^2+O(epsilon^(-1)); E D=O(1),
    epsilon^3 Var S -> 2A,
    epsilon Cov(D) -> (I+J)/2,
    epsilon^2 Cov(S,D) -> 0,

with I,J the identity and all-ones matrices of dimension c-1. The second array has S' in place of S. These follow from Riemann sums for p_k and p_k(1-p_k). Specifically int_0^infty x/(1+e^x) dx=pi^2/12 by the alternating exponential series; integration by parts gives int x^2 e^x/(1+e^x)^2 dx=pi^2/6 and int e^x/(1+e^x)^2 dx=1/2. Symmetry cancels the cross-covariance; shifting one color is only removal of its first physical mass coordinate and an O(1) count change.

We justify the full local limit in the required dimension, rather than relying on a one-dimensional weak CLT. Let N=floor(1/epsilon). Fourier variables are phi in [-pi,pi] for mass, theta_j in [-pi,pi] for D_j. The phase of color j<c at index k is theta_j+k phi; of last color it is -sum theta_j+k phi (or k+1 in the shifted array). Each Bernoulli contributes absolute characteristic factor <=exp(-2p_k(1-p_k) sin^2(phase/2)). For k<=N the coefficient p_k(1-p_k) is bounded below by a positive constant, including the shifted array.

For every theta, sum_{k<=N} sin^2((theta+k phi)/2) >= (N-|sum_{k<=N} e^(ik phi)|)/2. When |phi|<=1/N, the identity N^2-|sum|^2=sum_{k,l}(1-cos((k-l)phi)) gives lower bound C N^3 phi^2. When |phi|>=1/N, the geometric sum divided by N stays bounded below one in absolute value: for 1<=N|phi|<=10 use uniform convergence to |sin(x/2)/(x/2)|<1, and for N|phi|>=10 use |sin(phi/2)|>=|phi|/pi. Thus outside |phi|<=N^(-3/2)log N the Fourier integral is exponentially small in log^2 N. On that range, if any theta_j has |theta_j|>N^(-1/2)(log N)^2 then all phases of that color, k<=N, remain a circular distance at least order N^(-1/2)(log N)^2 from zero (since k|phi|<=N^(-1/2)log N); again exponential suppression. This proves that the origin is the only contributing lattice arc, with no hidden periodic multiplier.

On the major box scale phi by epsilon^(3/2) and theta by epsilon^(1/2). The centered characteristic function has the corresponding Gaussian covariance limit. To check expansion uniform on the logarithmic box truncate k at N log^2 N (total tail probability superpolynomially small). A Bernoulli log-characteristic factor has centered quadratic approximation with error O(p(1-p)|phase|^3) for small phase. Summing gives O(N^(-1/2) log^6 N), using sum p=O(N), sum k^3 p=O(N^4). The limiting covariance is positive definite, so the remainders and Gaussian domination allow integrating. For instance the exact quadratic centered Fourier exponent is uniformly bounded above by -C(N^3 phi^2+N sum theta_j^2) in modulus on that box, by the converging rescaled covariance (the third-order error is o(1)). Set epsilon=sqrt(A/n), so the scaled deviations of targets S=n or S'=n-1 and D=0 all tend to zero.

Fourier inversion therefore gives for each of the two target events

    Pr(S=n,D=0) ~ epsilon^((c+2)/2) /
         [pi^((c-1)/2)*sqrt(c)*sqrt(4*pi*A)],

with the same formula for S'. The determinant factor c is det(I+J). The optional term has relative weight q/(1+q)->1/2. This recovers Euler's optional-mark fraction and adds the missing mass-lattice factor.

## Extract the constant

Euler–Maclaurin on sum_{k>=1}log(1+e^(-epsilon*k)) gives

    log P(e^-epsilon) = pi^2/(12 epsilon) - (log 2)/2 + O(epsilon).

The integral follows again by the alternating exponential expansion. Thus P^c q^(-n) ~ 2^(-c/2) exp(2sqrt(A n)). Multiplying the joint probability and 3/2 optional factor proves the stated formula after substituting epsilon=sqrt(A/n).

## Exact coefficient replay

Computed the coefficients through n=4000 for c=4,5,6,7,8 by BigInt: increment d and multiply the running bounded-part product by (1-q^d)^(-c) using c sequential partition convolutions; add both shifted terms at cT_d and cT_d+d+1. No asymptotic estimates used to produce the integer counts. Ratios exact coefficient / main asymptotic at n=4000:
- c=4: 0.9958111477
- c=5: 0.9969630699
- c=6: 0.9984231578
- c=7: 1.0001534671
- c=8: 1.0021287528.
These ratios are numerical illustrations, the proof is the lattice limit.

## Three archived mechanisms

- [Microscopic saddle characteristic function with complex coefficient domination](https://github.com/eliottcassidy2000/math/commit/43693694aa14c713d9d2e7c156caf5d41fdeea25) motivates proving the minor-arc suppression explicitly before transferring a generating function to coefficients.
- [Phase-lattice local Gaussian law for Rule 30 returns](https://github.com/eliottcassidy2000/math/commit/9659531f510f871726736cbbd1ffe9ab0903e6bf) distinguishes a weak Gaussian from the actual marked local lattice probability. Here the common length register costs c-1 dimensions.
- [Tilted run endpoint-resolved local lattice law](https://github.com/eliottcassidy2000/math/commit/a300b8803158486da7a45d1df374fa769ff8da58) keeps a named endpoint under the tilt. Our optional size-one piece similarly shifts only the last color rather than replacing its arithmetic mark by an approximate mean.

Exact asymptotic for a synthetic marked valid-rank observer. Not an asymptotic for unlabelled tournament classes, prime gaps, or the unknown-partition adaptive minimax.
