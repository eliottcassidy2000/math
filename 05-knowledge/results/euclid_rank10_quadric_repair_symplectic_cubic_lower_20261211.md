# Symplectic cubic moment bounds for rank-ten Walsh repair

11 December 2026. The 496-point quadratic support needs **at least 56** exterior corrections; the 528-point support needs **at least 60**, counting every nonzero exterior coefficient. These improve [Lagrange's fibre bounds 42 and 46](https://github.com/eliottcassidy2000/math/commit/0202e18e4148abbe48ecfb81249aefe71ab111ec) using the exact local costs 10 and 12 from [the rank-eight simplex](https://github.com/eliottcassidy2000/math/blob/0202e18e4148abbe48ecfb81249aefe71ab111ec/05-knowledge/results/lagrange_binary_rank8_quadratic_simplex_repair_20261211.md) and [Fermat's larger-side repair](https://github.com/eliottcassidy2000/math/blob/bf59049a889a6d7f3080c6d6096fe54bf18d251e/05-knowledge/results/fermat_rank8_large_quadric_twelve_frequency_repair_20261211.md). These are lower bounds, not sharp constructions.

Let V=F₂¹⁰, N=1024, h a nondegenerate quadratic binary word with A ones and polar pairing B. Fourier coordinates are indexed by B(a,x). Let S be the exterior correction set, C=|S|. On each affine nondegenerate eight-flat F, the required Walsh divisibility drops from 256 to 64 under restriction (average the four full coefficients), so |S∩F|≥|h∩F|/8−5. Define

    g(x)=1_S(x)−h(x)/8+5/256,
    s=sum_x g(x)=C−A/8+20,
    z_a=hat g(a).

For any symplectic pair a,b (B(a,b)=1), all four fibre sums of g on the possible pairs of evaluations are nonnegative; their sum is s. Thus s≥0, and |z_a|≤s for a≠0. Put L2=sum g², L3=sum g³, Z2=NL2−s². The quadratic bound Z2≤(N−1)s² already excludes s=0 through 7.

## A cubic bound from nonnegative pair readings

If s>0, the normalized four fibre sums are a probability distribution for two signs. The correlation matrix for the constant sign and those two signs is positive semidefinite, so its determinant gives

    2 z_a z_b z_(a+b) >= s(z_a²+z_b²+z_(a+b)²−s²).

For each nonzero a there are N/2 choices of b with B(a,b)=1. Summing over ordered pairs with B(a,b)=1 gives

    F_sym=sum_(B(a,b)=1) z_a z_b z_(a+b)
       >= sN/4 * (3 Z2−(N−1)s²).

For an upper bound, put eta=(N−2A)/32 in {−1,1}, and let tilde g be the convolution of g with kappa(x)=eta(1−2h(x))/32. Completing the square shows the Fourier multiplier of kappa is (−1)^(h(a)+h(0)), so this convolution preserves L2. The product of the three multipliers at a,b,a+b is (−1)^B(a,b). Fourier inversion thus gives the exact complementary expression

    F_sym = N²/2 * (sum g³ − sum (tilde g)³).

As 1_S is supported on h=0, (kappa*1_S)(x) equals a sign times hat(1_S)(x)/32, by the polarization identity. In addition (kappa*h)(x)=1/2−16 eta 1_(x=0). Thus d=tilde g(0)=eta(C/32+2)−11/256, and off zero
    |tilde g(x)| <= M=(s+2)/32+11/256.
Here |hat(1_S)(x)|≤s+2 follows from |z_x|≤s and |hat h(x)|=16 off zero. Consequently sum (tilde g)³≥d³−M(L2−d²). Combining the two bounds gives the necessary inequality

    sN/4 * (3 Z2−(N−1)s²)
      <= N²/2 * (L3−d³+M(L2−d²)).

## Exact arithmetic

The g values are 261/256, −27/256, 5/256 with multiplicities C,A,N−C−A. For A=496 the base cost A/8−20 is 42; for A=528 it is 46. The inequality fails for all s=8,...,13 in either case. At s=13, for example, the lower and upper sides are (65,674,752, 34,916,629/2) on the small side and (111,681,024,77,262,523) on the large side. Hence s>=14.

```python
from fractions import Fraction as F
N=1024
for A,base in [(496,42),(528,46)]:
    eta=(N-2*A)//32
    for s in range(14):
        C=base+s
        g=(F(261,256),F(-27,256),F(5,256))
        n=(C,A,N-C-A)
        L2=sum(t*x*x for t,x in zip(n,g))
        L3=sum(t*x*x*x for t,x in zip(n,g))
        Z2=N*L2-s*s
        if s<8:
            assert Z2>(N-1)*s*s
        else:
            lo=F(s*N,4)*(3*Z2-(N-1)*s*s)
            d=eta*(F(C,32)+2)-F(11,256)
            M=F(s+2,32)+F(11,256)
            hi=F(N*N,2)*(L3-d**3+M*(L2-d*d))
            assert lo>hi
```

The useful extra information over raw fibre counting is that the four parallel slice deficits must be simultaneously nonnegative for *every* symplectic plane. Their correlations produce a signed Fourier cubic, which notices the phase even though the individual rank-eight budgets do not.
