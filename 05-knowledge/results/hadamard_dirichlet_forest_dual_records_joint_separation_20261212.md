# The two forest records have an exact joint law and asymptotically separate

In the [recursive lower-edge peel](https://github.com/eliottcassidy2000/math/commit/d9a5e5402443a40ec65083763dbf3158f0e0bc0b), stop at residual log-depth fraction rho. Use coordinates r for the remaining fraction at a site and B=r(A-1) for its excess contribution exponent. The angular depth is D=r+B. The original stick is at r=1 with B_0 having survival 1/(1+b). Later sites have intensity
\[
 \frac{k\,dr\,db}{(r+b)^2},\qquad \rho<r<1,\quad b>0.
\]
Define B_min over all sites, and D_max likewise. Large physical contribution means small B, whereas a deep angle means large D.

## Joint finite-cut law

For b>=0 and q>=1+b, the exact joint probability is
\[
 \Pr(B_{\min}>b,\ D_{\max}\le q)
 =\left(\frac1{1+b}-\frac1q\right)
   \left(\frac{\rho(1+b)}{\rho+b}\right)^k
   \exp[-k(1-\rho)/q].
\]
For q<1+b the probability is zero. Indeed the first stick requires b<B_0<=q-1, giving the first factor. At a later site the forbidden conditions B<=b and D>q are disjoint, since r<=1. The integrated intensities of those two sets are respectively k log[(rho+b)/(rho(1+b))] and k(1-rho)/q. Independent Poisson void factors give the formula.

Only the *first* stick can ever hold both records. If a later stick beats it for contribution, B<B_0, then D=r+B<1+B_0, so that same stick cannot beat its angle. In particular the probability of a common winner is exactly
\[
 \int_0^\infty
   \frac{\exp[-k(1-\rho)/(1+b)]}{(1+b)^2}
   \left(\frac{\rho(1+b)}{\rho+b}\right)^k\,db .
\]
This comes from conditioning on the first stick's B coordinate and again forbidding the two disjoint sets.

## Boundary zoom and independence of the entire winning contribution

Set B=rho*x and r=rho*u. On bounded x-windows the later intensity becomes k du dx/(u+x)^2, with 1<u<1/rho, so the first B winner scales to X with survival (1+x)^(-k). Given X=x, its location U has density (1+x)/(u+x)^2 on u>=1. Thus (U+X)/(1+X) is Pareto(1), independent of X.

This entire winning pair (X,U) is asymptotically independent of D_max, whose limit has CDF (1-1/q)exp(-k/q) for q>=1. One can see scalar independence by substituting b=rho*x in the finite-cut joint law. For the winning location too, fix M and restrict to B<=rho*M, which locates the winner with probability approaching 1-(1+M)^(-k). Only D>=1 can matter to the angle maximum because the anchor already has D>=1. The two sets of later sites overlap only when 1-r<=rho*M and B<=rho*M, a rectangle of intensity O_k(rho^2 M^2). The anchor is in the small-B set with probability O(rho*M). After discarding these negligible overlaps the Poisson restrictions (and the untouched anchor) are independent. Let rho decrease first and then let M increase.

The deepest-angle and strongest-contribution records therefore come from disjoint parts of the marked geometry at deep cutoffs, not merely different winners by chance. The first epsilon->0 and then rho->0 are iterated limits in the marked model.
