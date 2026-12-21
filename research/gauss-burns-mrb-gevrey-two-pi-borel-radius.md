# Burns's periodic endpoint has sharp Gevrey order two

For [Burns's word-complexity deformation](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM), extend C(a)=sum_{n>=1} (-1)^n[(1+a(n-1))^{1/n}-1] to a>=0. The shapes are the varying-volume version of his [hypercube edges](https://marvinrayburns.com/ThegeometryV11.pdf). [Erdős's Euler fold](https://github.com/eliottcassidy2000/math/blob/b27205538e13496da7f15f6073a6204ef75231a1/research/erdos-mrb-burns-family-smooth-nonanalytic-corner.md) shows that all right derivatives exist at the periodic endpoint and are the Abel values of the differentiated terms there. We use that exact formula to measure how strongly analyticity fails. This is separate from the concavity problem on a>=1.

Let D_k=C^{(k)}(0+). Then
    D_k/[(k-1)!^2 pi^(-k)] = (-1)^(k-1) [-2 cos(k pi/2)+o(1)].
In particular the formal Taylor jet has sharp Gevrey order two in the derivative normalization: |D_k|<=K pi^(-k)(k!)^2, but no bound with (k!)^s, s<2, and any fixed exponential factor. The Borel transform of the formal Taylor series, sum D_k t^k/(k!)^2, has exact radius pi and nonremovable boundary points at +/- i pi. No Borel summability claim is made.

## Factorization and Abel poles

The differentiated term at zero is
    (1/n)_(falling k)(n-1)^k =
      (-1)^(k-1)(k-1)! n^(k-1) P_k(1/n),
    P_k(z)=(1-z)^k product_{j=1}^{k-1}(1-z/j).
Write P_k(z)=sum (-1)^l e_(k,l) z^l; the e_(k,l) are elementary symmetric functions of k ones and 1,1/2,...,1/(k-1). For fixed l, e_(k,l)/k^l -> 1/l!; the upper bound is (k+H_(k-1))^l/l!. For example the limit follows by removing the repeated choices from the lth power of the total weight: the squared-weight sum is O(k), so for fixed l the repeated-choice loss is O_l(k^(l-1)).

For m>=1, the Abel sum A_m of sum (-1)^n n^m is exactly
    A_m=m! sum_{j in Z} [i pi(2j+1)]^(-m-1).
Indeed it is the mth derivative at 0 of -e^t/(1+e^t). Integrate this meromorphic function divided by t^(m+1) over expanding squares with real sides at +/-2pi N and imaginary sides at +/-2pi N. The integrals tend to zero because the generating function is uniformly bounded there and m>=1; each odd pole has residue -1 in the generating function. The coefficient at zero therefore equals the displayed sum divided by m!. The Abel values A_m for m<=0 are bounded by one (geometric sum at zero exponent, ordinary alternating sums at negative exponents).

## Normalize and keep only the nearest pair

After taking the Abel sum of the finite Laurent expansion and factoring (-1)^(k-1)(k-1)!^2 pi^(-k), the contributions with l>=k-1 tend to zero: their absolute sum before the second factorial normalization is at most P_k(-1)=k*2^k, while the normalizing denominator is (k-1)! pi^(-k).

For l<=k-2 the absolute normalized pole contribution is bounded by a constant times
    e_(k,l) pi^l (k-1-l)!/(k-1)! .
For l<=k/2 this is dominated by B^l/l! with one absolute B, using the elementary symmetric bound and the first l falling factors of k-1. For k/2<l<=k-2 it is at most [pi(k+H_(k-1))]^l/(l!)^2 (the falling factorial is at least l!), summably negligible as k grows. These bounds justify the limit in the normalized sum. For every fixed l the poles farther away than +/-i pi vanish exponentially. The two nearest poles give
    2 Re[ i^(-k) sum_l (-i pi)^l e_(k,l) (k-1-l)!/(k-1)! ]
    = 2 Re[i^(-k)(exp(-i pi)+o(1))]
    = -2 cos(k pi/2)+o(1).
This proves the asymptotic including its even/odd split. The two branches here are the two nearest poles of the Abel generating function; the number pi isn't inferred from a fit to Burns's greedy-residue formula.

## Boundary interpretation

The root test after dividing by (k!)^2 gives radius pi, using the even subsequence for equality. Along t=i pi r with real r increasing to 1, the real part uses only the even k. Its coefficient is (2+o(1))/k^2, since i^k cos(k pi/2)=1 for even k. The real radial derivative therefore tends to +infinity by comparison with the even harmonic series. Thus +i pi is nonremovable, and reality of the coefficients gives the same for -i pi. This refines real smoothness and nonanalyticity of the original endpoint: the factorial-rescaled jet has a genuine, explicitly located first boundary.
