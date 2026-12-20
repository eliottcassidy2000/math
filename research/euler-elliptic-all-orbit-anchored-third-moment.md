# Exact skew of the split-fiber elliptic trace

For a uniform reduced degree-four branch divisor on P^1(F_q), conditional on a named rational point not being a branch, normalize the twist to split at that point. In addition to the [all-orbit first and second moments](https://github.com/eliottcassidy2000/math/blob/8ec7a665a434ce495cdad6d317ddfbbd3f3415cd/research/elliptic-projective-paley-all-orbits-gram.md), the third raw moment of the Frobenius trace is exactly

    E[a_q^3] = -2q + 1/q + 6/q^2.

If instead the named point is a branch, the third moment is zero by twist symmetry within the monic cubic family. Thus the split fiber changes more than the mean.

For the quartic formula put the named point at infinity. Set N=q^4-q^3, h(x)=chi(f(x)) and S=sum h(x), so a=-(1+S). Write D=q^4-2q^3+2q^2-2q+1, C=3-2q and L=1-q for the diagonal, off-diagonal and one-site signed sums from the previous note. For x!=y, the mixed sum over f of h(x)^2 h(y) is also C: squarefree Möbius expansion permits only the constant residual because the two evaluation coordinates of a monic residual of degree >=2 are independently uniform.

For three distinct sites x_1,x_2,x_3 the product sum is 6-q^2. To see this, expand squarefreeness by f=D_0^2 g, excluding D_0 vanishing at the probes. The degree-four residual sums to zero by independent uniform evaluations. The constant residual gives the degree-two coefficient of (1-qu)/(1-u)^3, namely 6-3q. The middle residual is a monic quadratic. Its value triples v_i satisfy sum c_i v_i=1, with c_i=1/product_{l!=i}(x_i-x_l), by Lagrange interpolation. Their signed sum is q. Indeed chi(product c_i)=chi(-1), whereas the sum of chi(u_1 u_2 u_3) over u_1+u_2+u_3=1 is q chi(-1): fixing u_1, the two-variable inner sum is -chi(-1) unless u_1=1, when it is (q-1)chi(-1). There are q-3 allowable linear D_0, each with Möbius sign -1. The sum is therefore 6-3q-(q-3)q.

Finally the sum over f of (1+S)^3 equals

    N + 4qL + 3qD + 6q(q-1)C + q(q-1)(q-2)(6-q^2).

Divide by -N and simplify. In the cubic family the nonsquare substitution f(X) -> c^(-3) f(cX) flips the trace. These are vertical finite-field moments, not a conclusion about rational rank.

Replay for small prime q: enumerate monic quartics; retain squarefree f; accumulate -(1+sum_x chi(f(x))) cubed. The predicted totals at q=3,5,7,11 are -270, -4780, -28266, -290950 respectively, from -N(2q-1/q-6/q^2).
