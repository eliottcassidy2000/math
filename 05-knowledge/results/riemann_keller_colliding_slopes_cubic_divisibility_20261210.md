# Two p-adically colliding slopes impose a cubic boundary congruence

December 10, 2026. The [mixed-characteristic boundary ladder](https://github.com/eliottcassidy2000/math/commit/58754bd1796fa75e45d6e527b41c2ca2a0d1a25f) assumes the directions stay distinct modulo p. Here two slopes remain distinct over Z_p but have the same reduction. For these directions, even allowing arbitrary formal extensions, the boundary difference has an exact p-adic cost governed by the second and third slope monomials.

After subtracting the first slope by a determinant-one shear, take lines x=0 and x=d y, where e=v_p(d)≥1 and d≠0. Degree by degree n≥2 prescribe (x+u,y), with coefficients u_n(0,y)=u_0 y^n and u_n(dy,y)=u_1 y^n (u_0,u_1 depend on n). Write N=n+1 and ν=v_p(N). There is a determinant-one formal extension over Z_p if and only if at every such degree

    u_1−u_0 ∈ p^[3e + ν − v_p(2) − min(ν,v_p(3))] Z_p.

This is an integral criterion for fixed Z_p boundary data; it is not a statement that a given isolated solution over Z/p^k lifts. For p≥5 the power is simply 3e+ν. The 2 and 3 corrections come from the two lowest surviving slope monomials, not from dropping either marked line.

## Linear image in mixed coordinates

Write y=Y+A(x,Y), X=x+B(x,Y), with A,B starting in order two. Then A_Y=B_x is equivalent to determinant one; the prescribed restrictions say A=0 and B=u on both lines. At degree n let a(t)=A_n(t,1), b(t)=B_n(t,1) and R(t)=t a(t)+b(t), t=x/Y. The closure equation is exactly R'(t)=N a(t). At t=0 require a(0)=0, R(0)=u_0. Thus R_1=0 and no other condition is imposed there. At t=d the remaining two equations are a(d)=0, R(d)−R(0)=u_1−u_0.

For j=2,…,N let r_j=min(ν,v_p(j)). Integral solutions of j R_j=N a_(j−1) are parametrized by (R_j,a_(j−1))=(N/p^r_j,j/p^r_j)c_j. For j=N this also imposes the top-coefficient cancellation needed for b to have degree at most n. Hence the two-component image, recording (a(d),R(d)−R(0)), is generated over Z_p by

    w_j = d^(j−1) p^(−r_j) · (j, N d).

## Two columns generate

For j≥4, Cramer's rule expresses w_j in the span of w_2,w_3 with coefficients

    d^(j−2) p^(r_2−r_j)(3−j),    d^(j−3) p^(r_3−r_j)(j−2).

Both are integral. For the first use v_p(j)≤j−2. For the second use v_p(j)≤j−3, with the sole exception j=4,p=2, where the factor j−2 supplies the missing unit of valuation. The first coordinate ideal of the two generators has valuation e+v_p(2)−r_2: the other valuation is 2e+v_p(3)−r_3, at least 2e. Their determinant has valuation 4e+ν−r_2−r_3 (the remaining factor is 3−2=1 up to sign).

Intersecting this rank-two lattice with the vertical axis subtracts the first-coordinate valuation from its determinant valuation. This follows by dividing the first row by its common p-power and taking its primitive kernel vector, or by elementary column elimination. The remaining order is 3e+ν−v_p(2)−r_3, as claimed. Any compatible pair of boundary coefficients can therefore be realized already using degrees 2 and 3 in the slope variable together with the free constant in R. Apply this at each homogeneous degree and invert the mixed coordinate change to obtain the formal map.

For example at p=5 and d=5 the degree-two boundary discrepancy must be divisible by 125, not just by 5 or 25; at degree four it must be divisible by 625. This contrast with two transverse directions already occurs for integral boundary values and does not require pinning an extension.
