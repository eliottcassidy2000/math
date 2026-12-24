# Uniform safe mass 1/70 for every nontight thirteen-term arithmetic progression

2026-12-24. Sharpens the [uniform AP classification and 1/2156 lower bound](https://github.com/eliottcassidy2000/each-problem/commit/70bd12a324791f229f7568e707a68ddd1b0e801e) without a finite exception census. The lower bound is not claimed sharp. Normalize a,d positive with gcd(a,d)=1 for runner set V={a,a+d,...,a+12d}; put A=a+12d, and let m(V) be the measure of phases where all clearances exceed 1/14. Dilation preserves m. Then

    a=d=1: m=0;
    otherwise: m>=1/70.

## 1. Sum actual slack on the d-grid

At t=j/d all 13 phases coincide and a*j mod d permutes the grid. The interval radius (||aj/d||-1/14)_+/A is safe by the A-Lipschitz property of the minimum clearance. All nonempty such intervals are disjoint because even their diameter is <=6/(7A)<1/d. Therefore

    m >= (2d/A) * (1/d) sum_(j=0)^(d-1) (||j/d||-1/14)_+.

The average is >=11/63 for every d>=2: using all untruncated distances and restoring the j=0 negative term alone gives >=1/4-1/14+1/(14d) for even d, and >=1/4-1/(4d²)-1/14+1/(14d) for odd d. At d=3 the latter is 11/63; for odd d>=5 it is >=5/28. Thus whenever d>=2 and a<=12d,

    m >= (22/63)*(d/A) >= 11/756 > 1/70.

## 2. Exact initial two-wall band

For a>d the entire interval (1/(14a),13/(14A)) is safe: every physical phase v*t is strictly between 1/14 and 13/14. Its reflection is disjoint, so

    m >= 12(a-d)/(7aA).

This is the literal two-wall width, stronger than a symmetric neighborhood of just one maximum. If a>=12d then a-d>=11a/12, A<=2a, hence m>=11/(14a). For a<=54 this is >=11/756>1/70. The case d=1, 2<=a<=12 also follows from the same bound: a-d>=a/2 and A<=24 give m>=1/28.

## 3. Sum the central a-grid tent, with exact quadrature loss

For the remaining a>=12d, a>=55, use t_j=(j+1/2)/a. Then at_j is a half-integer, and u_j=d t_j mod1 runs over a rotated a-grid by coprimality. The minimum clearance is at least 1/2-12||u_j||. Thus radius f(u_j)/A is safe, where

    f(u)=(3/7-12||u||)_+.

These intervals are pairwise disjoint because their diameter is at most 6/(7A)<1/a. The periodic tent has integral (3/7)^2/12=3/196. Its two convex corners (at distance 1/28 from the integer) have slope jump +12 each; the apex has negative slope jump -24.

For a shifted midpoint grid of spacing delta=1/a, integration of a linear function on each cell is exact. A convex hinge of slope jump J>0 inside one cell contributes at most J delta²/8 to integral minus midpoint sum, since that difference is J (delta/2-|corner-center|)^2/2. Negative jumps only help the lower bound. Therefore

    (1/a)sum_j f(u_j) >= 3/196-3/a².

It follows, using A<=2a,

    m >= (2a/A)(3/196-3/a²)
       >= 3/196-3/55² > 1/70.

This covers all primitive parameter pairs, with no finite scan. The tight pair a=d=1 remains characterized by the 14-point pigeonhole principle, not by any claimed general tight rigidity.

The three bands retain actual binding slopes and independent grid centers, related in method to the [single-tail independent peak criterion](https://github.com/eliottcassidy2000/math/commit/e59d407461e8cd0e05c67d62b0efbad1bfee26d9), the [old circular gap convexity proof](https://github.com/eliottcassidy2000/math/commit/25f8bbed6532c19ddf8a98015f13574323ab3dce), and [primitive tight-AP free-rider](https://github.com/eliottcassidy2000/math/commit/c189d224848a08850b57b4b669d4524ac62fcc9c). The grid tent takes advantage of linearity between its named kinks; it does not assume independent runner phases. This is an AP family theorem, not a proof for all thirteen speeds.
