# High-budget #699 address counts: exact eventual maximum and its Haar tail

This complements the small-budget marked overlap laws of Shannon and Euler. Put H=lambda/2, the half-side after the unimodular diamond-to-square map. For a unimodular planar lattice let N_H count primitive directions in [-H,H]² up to sign. Then for all sufficiently large H,
```
max_lattice N_H = floor(2 H²)+2 = floor(lambda²/2)+2.
```
The maximizing geometry is a short vector nearly parallel to an edge and a single nonzero row at bounded transverse height. The usual fixed-lattice density is only 2/zeta(2) times H². For Haar sampling, above any fixed multiple b H² with 2/zeta(2)<b<2, the rare probability is asymptotic to an explicitly marked cusp integral divided by H². This is the address geometry, not a prime witness theorem.

## One row formula at every cusp depth

Choose a shortest nonzero sup-norm vector v. It is primitive; its sup norm u is <=1 by Minkowski. After signed axis permutations write v=(u,kappa u), 0<=kappa<=1, and set t=H u. Complete it to a lattice basis. Nonzero sign-classes choose det(v,x)=m>0. Along the row the horizontal step is u; its horizontal length inside the square is H ell_kappa(m/t), where for s>=0
```
ell_kappa(s)= 2                       for s<=1-kappa,
              (1+kappa-s)/kappa       for 1-kappa<s<=1+kappa,
              0                       after that.
ell_0(s)=2 1_{s<=1}.
```
Rows touching at a point can contribute at most one, included in the error. The row is in basis coordinates (r,m), so primitive means gcd(r,m)=1. Counting coprime integers in an interval has error O(tau(m)) by ordinary divisor inclusion-exclusion, independently of the shear of the second basis vector. The m=0 row contributes one direction for H>=1. Thus
```
N_H = 1 + H² W(t,kappa) + O(1+t log(2+t)),
W(t,kappa) = (1/t) sum_{1<=m<=t(1+kappa)}
                           (phi(m)/m) ell_kappa(m/t).
```
This estimate is uniform over unimodular lattices.

Two consequences suffice. First, as t tends to infinity W tends to 2/zeta(2), uniformly in kappa: sum_{m<=x} phi(m)/m=x/zeta(2)+O(log(2+x)), and partial summation against the bounded monotone slice function gives error O(log(2+t)/t). The integral of ell on [0,infinity) is 2, by area preservation under the shear. Second, the unweighted right-endpoint sum of ell is at most its integral, so W<=2. For nonzero kappa, the strictly sloping portion makes the Riemann inequality strict. For kappa=0 we have W=(2/t) sum_{m<=t} phi(m)/m, so equality is possible only at t=1. For bounded t away from zero W is upper semicontinuous, using the closed-square convention at the horizontal boundary. If t tends to zero there are no nonzero rows.

## The eventual exact maximum

For the lower bound take v=(1/H,0) and choose a vector of height H for the second basis vector, with horizontal shift such that row 1 begins at the left boundary. Row 1 contains floor(2H²)+1 vectors and every one is primitive; row 0 adds one direction.

If a sequence of competing lattices at H tending to infinity beat this count, then their W values tend to 2 by the uniform error (t<=H). From the preceding bounds and compactness this forces t->1 and kappa->0. Therefore only row m=1 can be present for all large terms of the sequence. If t>=1 its horizontal length divided by u is at most 2H². If t<1 and kappa>0, put s=1/t>1; its length divided by u is H² s(1+kappa-s)/kappa<=H², since the expression decreases for s>=1 until the slice ends. The horizontal case t<1 has no row. Hence row 1 contributes at most floor(2H²)+1 and row 0 at most one, a contradiction.

## Explicit high-side Haar tail

For each 2/zeta(2)<b<2 the inequality W(t,kappa)>b forces t to a bounded interval away from zero. At large H a primitive short vector with u<=T/H is unique up to sign, since the determinant of any two linearly independent such vectors has magnitude <=2T²/H²<1. By the primitive Siegel mean formula, its unoriented vector measure is Lebesgue divided by 2 zeta(2). Fold into the eight sectors v=(u,kappa u) and change u to t/H; the Jacobian is t/H². It follows that
```
lim H² Haar{N_H>b H²}
 = (4/zeta(2)) integral t * 1_{W(t,kappa)>b} dt d kappa,
   t>0, 0<=kappa<=1.
```
The equality boundary is null: within each finite cell of active slices and breakpoints, W as a function of t has the form A(kappa)/t+B(kappa)/t², so it cannot be a positive constant on any interval. This justifies replacing the exact lattice count by its cusp limit.

Near the maximum b=2-epsilon only row 1 can contribute above threshold, by the same compactness rigidity. Then t>=1 and for t<=2/b the allowed kappa interval is [0,(1-1/t)/(bt-1)] (solving the flat or sloping slice formula; the endpoint is less than 1 for b close to 2). Thus the tail constant is exactly (4/zeta(2)) times the integral of (t-1)/(bt-1) from 1 to 2/b, and is asymptotic to epsilon²/(2 zeta(2)) as epsilon tends to zero. The order of limits is H first, then epsilon. For rational addresses the Haar statement can be read as the fixed-budget horocycle limit followed by the large-budget limit; no uniformity in simultaneous arithmetic growth is asserted.

Archive prompts: the Pollock primitive cusp census (bbac153a), the unimodular square chart for lag-two Rule 30 (297b1525), and three-pencil tetrahedra at the Minkowski edge (b5e5d872). They suggested resolving the row parameter before unfolding the cusp, and distinguishing the one-direction extremizer from the bulk density.
