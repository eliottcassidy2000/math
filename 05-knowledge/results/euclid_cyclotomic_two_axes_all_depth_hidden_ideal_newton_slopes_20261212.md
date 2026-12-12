# The mod-p hidden ideal for two cyclic axes at every equal depth

This extends the [depth-two graded ideal](https://github.com/eliottcassidy2000/math/commit/bc6a2f884973928d62d324bca94e760a85772565) and [exact depth-two nilpotence](https://github.com/eliottcassidy2000/math/commit/7da459d51c512b1c9cde1fbc77a9fa7396dada93). For two C_(p^a) axes, the entire mod-p hidden ideal is described by products of finite slope lifts. No choice of logarithm coordinates is needed.

Let N=p^a, Q=p^(a−1), E=N−Q, A=F_p[X,Y]/(X^N,Y^N), and m=(X,Y). Let J be the kernel of the joint branch reductions. Put Δ=X^pY−XY^p. For 0≤r≤Q define
```
w(0)=0,    w(r)= Σ_(j=1)^r p^(1+v_p(j)).
q(r)=max(0,E−pr−w(r)).
```
For ordinary degree D choose r_D as the smallest such r with D−r+w(r)≥E. The degree-D initial ideal of J is exactly the degree-D part of (Δ^(r_D)) in A. For D≥E this says simply that all terms of that degree are hidden. Thus for D<E the visible graded dimension is
```
min(D+1,(p+1)r_D).
```
In particular the minimum hidden degree is min_r max((p+1)r, E−w(r)+r). Only the two r immediately bracketing w(r)+pr=E can optimize (including equality).

## Necessary multiplicities from a Newton basis

Primitive top branches use a parameter u truncated at u^E. Their slopes can be normalized as (1,c+pd), c∈F_p and 0≤d<Q, plus the vertical lifts (pd,1). Lower branches follow by substituting u↦u^(p^k) into a lifted primitive branch and reading the smaller truncation. Fix a finite direction c. Put y_c(X)=(1+X)^c−1 and V=Y−y_c(X). At slope c+pd,
```
V_d=(1+X)^c((1+X^p)^d−1).
```
Any two distinct lifts have v_X(V_d−V_i)=p^(1+v_p(d−i)). Consider the Newton basis N_r(V)=∏_(0≤i<r)(V−V_i), in that exact order. For every d its valuation at V_d is at least w(r); for d=r<Q it is exactly w(r). Indeed for each p^j the number of integers in 0,...,r−1 congruent to d mod p^j is at least floor(r/p^j), with equality when d=r. Counting v_X differences by their successive increments gives the claimed bound; zero factors cause no problem.

Expand f(X,y_c(X)+V)=∑ f_r(X)N_r(V). Evaluation at d=0,1,...,Q−1 gives v_X f_r≥max(0,E−w(r)) for r<Q by induction: earlier terms already vanish modulo X^E at every slope, and later Newton factors vanish at d=r. Each N_r has ordinary initial form V^r because the V_i are O(X^p). Distinct initial monomials for distinct r prevent cancellation of the least ordinary degree. Thus the degree-D initial form in (X,V) has no V^r term when D−r+w(r)<E. The function w(r)−r is increasing, so in the original coordinates the degree-D form is divisible by (Y−cX)^(r_D). The same reasoning at the vertical direction gives X^(r_D). Multiplication over all directions gives Δ^(r_D).

## Explicit lift, and generators of the actual ideal

For each r take the product G_r of the first r branch equations in every direction. Use factors Y−((1+X)^(c+pd)−1) for all finite directions c and d=0,...,r−1, and X−((1+Y)^(pd)−1) for the vertical direction. Its initial form is Δ^r up to a field unit. On a primitive branch the r factors in its base direction contribute at least w(r), while the other pr factors each contribute exactly 1. Hence
```
G_r · m^(q(r)) ⊂ J.
```
At degree D the condition r=r_D and D≥(p+1)r is equivalent to having enough degree beyond G_r for the required q(r). Multiplying by homogeneous polynomials produces every permitted initial form. To get the **actual ideal**,
```
J = Σ_(r=0)^Q G_r · m^(q(r)).
```
Indeed subtract a displayed lift of the current initial form and repeat in strictly higher degree; the truncated ring makes this finite. Any ordinary degree ≥E is handled by r=0. All arguments concern mod p reductions at equal depths, not higher precision or an integral absolute comparison.

## Direct graded ranks

Eliminate branch evaluation columns in descending ordinary degree. The rank increment is the dimension at that grade because all higher columns are already present and the kernel with that filtration is exactly J. Nine direct cases match the formula:
```
prime p=2, depths 1,2,3,4: visible ranks 1,3,9,30
prime p=3, depths 1,2,3:   visible ranks 3,18,126
prime p=5, depths 1,2:     visible ranks 10,150
```
For the depth-three ternary chart (729 source monomials), the first hidden degree is 12 and the visible layer dimensions are 1,2,...,12,12,12,8,8,4,4. The generator formula does not by itself claim an exact product-nilpotence index at depths beyond two.
