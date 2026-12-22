# Three primitive witness species of unrestricted one-read Jordan banks

Extend [the b=1 renewal pressure](https://github.com/eliottcassidy2000/math/blob/19dad06c649f93f8b7a480e4e8d25fae4dd1fd0e/research/hadamard-jordan-one-read-unrestricted-bank-entropy-renewal-pressure.md) and compare [Erdos's isolated unit-gap density at b=2](https://github.com/eliottcassidy2000/math/blob/f07bf2142a2d9c86722a7c42023d6a9ab46279eb/research/erdos-jordan-two-mark-hard-core-fixed-mass-entropy-unit-gap-density.md).

Every primitive interval at b=1 is one of three disjoint marked types:
S singleton (repeat, adjacent-occupied forced rank, or gap2 contraction);
H longer contraction (gap>=3);
P two-site spread (two nonvulnerable adjacent occupied sizes).
Let their counts be S,H,P. The certificate size is their sum. Uniformly sample a marked optimal one-read bank/partition pair with mass n (not an unweighted partition).

**Theorem.** A three-parameter analytic frozen pole gives the exact tilted logarithmic coefficient growth. In particular

    (S,H,P)/sqrt(n) -> (kappa_S,kappa_H,kappa_P)

in probability, with exponentially small fixed-deviation tails. Constants are defined by the derivative integrals below; numerical values approximately (0.39476910,0.36360103,0.03942001). Thus total certificate size /sqrt(n) tends to 0.79779014. The limiting primitive type proportions are approximately 49.4828%,45.5760%,4.9412%; the final figure is smaller than the b=2 short-spread proportion because singleton directions now consume almost half of the bank.

## Tilt all three physical species separately

Let s,v,w>0 be the fugacities of S,H,P. At frozen coordinate x>0 write t=e^(-x). The two endpoint weights and special pair weight become
    E=t+s*t^2/(1-t),
    I=s*t/(1-t),
    R_2=E^2+(2w-1)t^2
       =2w*t^2+2s*t^3/(1-t)+s^2*t^4/(1-t)^2.
The last expression displays the positive mark decomposition even when 2w-1<0.

The frozen length renewal functions are

    R(z)=E z + R_2 z^2 + E^2 I z^3/(1-Iz),
    G(z)=s z + v*(z/(1-z)^2-z).

A one-blank gap corresponds to a singleton contraction, hence weight s, and every longer gap j costs v*j for the named read. The run function retains the special double-single weight 2w. For each x and positive s,v,w, let lambda>max(1,I) satisfy R(1/lambda) G(1/lambda)=1; strict monotonicity gives a unique positive simple pole.

Define L(a,b,c)=integral log lambda(x;e^a,e^b,e^c) dx. The exact mass coefficient A_n(a,b,c) (weighted by exp(a S+b H+c P)) satisfies

    log A_n(a,b,c)/sqrt(n) -> 2 sqrt(L(a,b,c)).

Proof: the physical block freezing proof is unchanged. On compact fugacity sets in (0,infinity)^3 all factors for a marked site and its physical endpoint remain bounded by positive constants times the unweighted factor; the small-head product bound becomes product(C+C u_k), and the large-tail bound product(1+C exp(-epsilon*k/2)). Frozen block cut penalties increase only by a constant per cut (or at worst the same one gap length factor). The integrability limits are uniform on compact fugacity sets: lambda=O(1+t/(1-t)) at small x and lambda-1=O(sqrt(t)) at large x from the explicit R,G. Requiring two copies of size1 and increasing its multiplicity still leaves every occupancy/primitive type and chosen rank unchanged, so weighted coefficients in that seeded subseries are monotone as well. The same tilted-mass concentration and padding proof applies for every positive fixed fugacity.

## Differentiate only after retaining all types

The simple pole is differentiable (indeed locally analytic pointwise) in log fugacities. For each fixed x, log lambda is convex in the log fugacities, as limit of log positive frozen block polynomials divided by their length. Thus each partial derivative on a compact log-fugacity region is dominated by a difference quotient between fixed larger and smaller fugacity points. The head bound O(1+|log x|) and tail bound O(e^-x/2) on these larger regions are integrable. Dominated differentiation gives a differentiable L. No unsupported derivative of a numerical finite partition function is needed.

By the fixed coefficient limit,
    (1/sqrt(n)) log E exp(a S+b H+c P)
      -> 2(sqrt(L(a,b,c))-sqrt(L(0,0,0))).
Its derivatives at zero give kappa_i=(partial_i L)(0)/sqrt(L(0,0,0)). For a fixed deviation of any coordinate, use a sufficiently small positive or negative real tilt; differentiability ensures strictly negative Chernoff exponent at speed sqrt(n). Union over three coordinates proves joint convergence and exponential fixed-deviation tails. Since S+H+P<=floor(sqrt(2n+1))-1 by the exact local certificate ceiling, the normalized variables are bounded and all fixed moments at this law-of-large-numbers scale also converge.

## Numerical values and exact finite checks

Numerically integrated the frozen pole and differentiated the integral by symmetric small log tilts. For approximate values:
L(0)=2.54960283; kappa_S=0.3947690968, kappa_H=0.3636010319, kappa_P=0.0394200133. Their sum is 0.7977901420. The exact constants are the derivative integrals, not these quadrature approximations.

Independently evaluated the formal recurrence at (s,v,w)=(2,3,4),(4,2,1),(1,4,2) through n=25. In the running connector C_t replace the term y[(t-1)+sum(t-e-1)G_e] by v times the same expression plus (s-v) times the single gap2 term (1 when t=2, G_(t-2) when t>=3). All run weights are replaced as above, with the original separate t=1 boundary. Enumerating the literal primitive intervals of all actual partitions gave 27,888 partition evaluations and 78 exact BigInt coefficient comparisons, all equal. The numerical densities are not inferred from this short census.

## Three fresh past mechanisms

- [March S282b tile diagonal classification](https://github.com/eliottcassidy2000/math/commit/d932b7c02caf30f3ce1229016a1c25c3144a554d) separates grid coordinates rather than using a single absolute displacement; here singleton, contraction and spread all have different marked types even when width statistics coincide.
- [June apex core atlas: concentration index and singleton/doublet shapes](https://github.com/eliottcassidy2000/math/commit/df81cb08aadcd4088b45eb83a4c4a2ef6d4184be) motivates studying the shape categories before assigning aggregate entropy. Our three fugacities read actual witness species.
- [October safe Mahler code gap-block law](https://github.com/eliottcassidy2000/math/commit/49de77788cf3c8152627b53df41b59a14a3097cc) holds onto a local gap constraint under recurrence. Here the gap2 singleton and longer contraction are retained by different coefficients in the same renewal function.

This is a marked-bank LLN and fixed-deviation rate method. A b=1 exact prefactor and central Gaussian are not proved here. No assertion about unmarked tournament classes or prime adjacency.
