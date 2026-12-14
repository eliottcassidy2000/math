# The Poisson lattice correction is a Bernoulli phase polynomial

The [lattice control for the dense Granville expansion](https://github.com/eliottcassidy2000/math/commit/4d784723064a64e468c00d3e56dfb11abf9c28ba) has an exact phase rule, not only separate integer and half-integer cases. Let X be Poisson with mean t, r={t}, m=floor(t), and normalize A(t)=E|X−t|/sqrt(2t/pi). Uniformly in r,

    A(t)=1−B_2(r)/(2t) + [B_2(r)^2/8−B_3(r)/6]/t² + O(t^−3)
    B_2(r)=r²−r+1/6,  B_3(r)=r³−3r²/2+r/2.

The first coefficient vanishes at r=(3±sqrt(3))/6. At integer and half-integer intensities it gives −1/12 and +1/24. If the phase r is uniform on [0,1] and t=N+r, the first-order oscillation washes out but the phase-averaged ratio retains a **positive** 1/(1440 N²) correction:
     
    int_0^1 A(N+r) dr = 1+1/(1440 N²)+O(N^−3).

## Proof

The telescope k P(X=k)=t P(X=k−1) gives E|X−t|=2t P(X=m), valid also at integers. Stirling with its next remainder, using m=t−r, gives
     
    log A(t)= −r + (t−r+1/2) log(t/(t−r)) − 1/[12(t−r)] + O(t^−3)
            = −B_2(r)/(2t) − B_3(r)/(6t²) + O(t^−3).

Exponentiate. In averaging, expand 1/(N+r)=1/N−r/N²+O(N^−3). Both Bernoulli polynomials have zero mean, int r B_2(r)=0 by symmetry, and int B_2(r)^2=1/180. This proves the positive averaged coefficient. Continuing the logarithm and Stirling series supplies subsequent phase-polynomial coefficients; averaging should be performed after exponentiation and conversion to N. Thus erasing the lattice phase is not equivalent to using the nonlattice cumulants, even where the first averaged order happens to coincide.
