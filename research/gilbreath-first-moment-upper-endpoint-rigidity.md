# A rigidity test for the upper endpoint of the Gilbreath first-moment bracket

Assume RH and retain the [short-band reduction](https://github.com/eliottcassidy2000/math/blob/96dbe2ec84bace832e2155c6f14514b3ea0c7ef9/research/gilbreath-affine-phase-first-moment-short-band-tail.md). Let B be the nonnegative normalized prime weight on offsets log X<s≤(log X)^2. Its mean tends to one and its second moment is at most 4+o(1). Split the band at s=(log X)^(3/2), and let B_1,B_2 be twice the contributions from the two subbands, so B=(B_1+B_2)/2 and both means tend to one. Apply the same weighted upper-sieve proof separately: each band has logarithmic mass asymptotic to half the original, hence (E B_i^2\le4+o(1)) on the same mod-8 sample. In particular, the split introduces no new analytic hypothesis.

Write (M_X=E|Z|/(\log\log X/\log X)). The following gives an exact nonnegative accounting for the gap below the upper endpoint:
```
12 − M_X
 = [4 − (E[B_1²]+E[B_2²])/2]
   + E[(B_1−B_2)²]/4
   + E[g(B)] + o(1),

g(x) = x²             (0≤x≤2),
       (x−4)²         (x≥2).
```
Indeed the pointwise identity is (8\min(2,x)=8x-x^2+g(x)) for x≥0. Substitute the exact clipped first-moment formula of the source, then use (E B=1+o(1)) and the parallelogram identity for the two subbands. The first bracket is bounded below by o(1); the other displayed terms are nonnegative. Thus any positive lower bound on the mean-square difference of these *two* subbands yields a strict improvement over 12 without proving either subband concentrates. A split into m fixed logarithmically equal subbands gives the same identity with the mean pairwise squared difference in place of the two-band term, because (m^{-1}\sum E B_i^2-E B^2=m^{-2}\sum_{i<j}E(B_i-B_j)^2).

There is also a sharp characterization of any subsequence attaining 12. On that subsequence both subbands saturate their second-moment sieve bound; their difference tends to zero in L²; and (B) tends in L² to the two-point read (4\mathbf1_{B>2}), since (g(B)) is the squared distance to {0,4}. Its upper atom has mass approaching 1/4 by the first moment. Conversely these conclusions imply (M_X\to12). So the upper endpoint requires synchronized saturation across separate logarithmic bands, not merely a fat tail in one. This is a criterion for improving a conditional local-density estimate. It gives neither an unconditional moment asymptotic nor a prime-block occurrence law.
