# Where to place the singular half of an Erdős–Freud input

2026-12-12. [Shannon's singular-input transfer](https://github.com/eliottcassidy2000/math/commit/2caf448196121393929ed145e5bf151023956225) identifies the capped limiting distinct-sum profile for a prescribed probability law. We optimize that profile over the location of a fixed singular component. The continuous extremal inequalities below are unconditional; simultaneous discrete attainment uses the same placement-and-lift candidate as the cited transfer. This does not prove #819 or #840.

Fix c>0, 0<a<1, and let mu=(1-a) Uniform[0,1]+a nu. Set A=(c²/2)(1-a)², B=c²a(1-a), C=A+B. Assume nu*nu is singular, as is automatic for purely atomic nu. Among all such nu:
- The smallest total capped occupancy occurs at the single central atom nu=delta_(1/2).
- The largest occurs at nu=(delta_0+delta_1)/2.
Writing d=|1-C/2| and z_+=max(z,0), the two exact values are
```
D_min = min(C,2) - ((C/2-d)_+² - (C/2-d-A/2)_+²)/A,
D_max = min(C,2) - (A/2-d)_+²/A.
```
The minimum bound still holds if nu is arbitrary, including when its self-convolution contributes a nonnegative absolutely continuous term.

## Fold each sum window onto its displaced mate

For x in (0,1) outside a null set, let F(x)=nu([0,x]). The two absolutely continuous densities at x and x+1, from the uniform/uniform and mixed pairs alone, are
```
u(x)=Ax+BF(x),     C-u(x)=A(1-x)+B(1-F(x)).
```
This uses F rather than a density of nu; the one-unit translates cover the two windows with complementary probabilities. The total density C of these pairs is conserved across the mate windows. For h(u)=min(1,u)+min(1,C-u), their total occupancy is integral h(u(x)) dx. If nu*nu is singular it contributes no density and this is exactly the capped profile mass. Otherwise the discarded part only increases the cap. The function h is concave and symmetric, with
```
h(u) = min(C,2) - (|u-C/2|-d)_+.
```

## Two different optimizers

For the minimum, F is a convex mixture of the step functions 1_(x>=t) with t distributed as nu. Jensen bounds the occupancy below by the average of the single-atom occupancies. For a step at t, that occupancy is
```
D(t)= integral_0^t h(Ax) dx + integral_0^(1-t) h(Ax) dx.
```
Indeed the upper piece reflects by x -> 1-x and swaps u with C-u. If t<=1/2, then At<=A(1-t) and their sum is A<=C, so At is at least as far from C/2 as A(1-t). Thus D'(t)<=0 up to 1/2 and symmetry gives the claimed global minimum. Substituting the expression for h in D(1/2) integrates one positive part and gives the formula.

For the maximum, u(y)-u(x)>=A(y-x) for y>x. The inverse image of any interval of radius r centered at C/2 thus has length at most min(1,2r/A). At the balanced endpoint law, F(x)=1/2 in the interior and u(x)=C/2+A(x-1/2). This simultaneously attains the upper bound on length at every r. Integrating the tails of |u(x)-C/2| proves maximality, and the positive-part integral gives D_max. The endpoint move does not manufacture or disperse any absolutely continuous mass from the singular pairs themselves; it redistributes the mixed pairs between mate windows.

## Half uniform at c=2: both extrema and stability

Here A=1/2, B=1, C=3/2. Shannon's central atom is the unique minimum 9/8, whereas the balanced endpoint law is the unique maximum 3/2 in the class with singular self-convolution. The singular surplus is still 1/2 in both cases. At the center the remaining surplus is 3/8 absolutely continuous; at the balanced endpoints there is **no** absolutely continuous surplus. In both cases the total (scaled) representation mass is 2.

For one atom the exact value is D(t)=1+(t²+(1-t)²)/4=9/8+(t-1/2)²/2. Thus for arbitrary nu,
```
D - 9/8 >= (1/2) integral (t-1/2)² dnu(t).
```
For the maximum, D=3/2 requires 1/2<=u(x)<=1 almost everywhere. Taking the monotone edge limits forces nu{0}>=1/2 and nu{1}>=1/2. More quantitatively in the singular-self-convolution class put Delta=3/2-D. Testing the lower-cap loss on (0,t) gives F(t)>=1/2-t/2-Delta/t. Testing the upper loss on (1-t,1) gives F(1-t)<=1/2+t/2+Delta/t. For 0<t<1/2, monotonicity then bounds the interior absolute CDF error by t/2+Delta/t. Integration gives W_1(nu,(delta_0+delta_1)/2)<=3t/2+Delta/t, hence O(sqrt(Delta)) near the maximum.

A receipt for the tempting wrong equivalence “the location of purely singular input cannot matter”: for c=2,a=1/2, moving a whole central atom to just one endpoint gives 5/4, whereas splitting it across both endpoints gives 3/2. These have the identical singular surplus mass 1/2. What changes is where the uniform/atomic pairs land. This is also the distinction between the location marks and the aggregate surplus in the discrete transfer.
