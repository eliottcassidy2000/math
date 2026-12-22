# Joint determinant defect: exact dimension versus nilpotence-height tradeoff

Extends [the sharp two-axis Artin witness](https://github.com/eliottcassidy2000/math/commit/e6afaaf12a9bf19d4d5718eb4e848a35eb69b836). Write N=(a+1)(b+1), J=(t^(a+1)u,tu^(b+1)), g=t^a u^b, a,b>=1. In an Artin local k-algebra A with parameters T,U in its nilpotent maximal ideal m, require J(T,U)=0 but g(T,U)!=0. Count height as the nilpotence index min L with m^L=0.

**Exact Pareto law.**
- No witness is possible at height L<=a+b, because g is a product of a+b parameters.
- For a+b+1<=L<2 max(a,b)+1, the least possible dimension is N.
- At L>=2 max(a,b)+1 the least dimension is N-1.
If a=b the middle interval is empty. Thus for Euler's hidden (2,3) example the dimension-12 box needs height 6, whereas the one-state saving to dimension 11 forces height at least 7. The explicit compressed witness attains it.

## Why every optimal witness pays the extra height

Use the prior joint Hankel matrix H indexed by the (a+1)-by-(b+1) box and its complement, with diagonal λ(g)=1. The off-diagonal graph actually has at most one directed cycle: the 2-cycle between (a,0) and (0,b). To see this, every directed cycle contains (a,0) by the previous proof. Starting there, any step with j increasing cannot get back to j=0 without first decreasing i, which can only occur at j=0. Hence the next step must be a pure-t exception landing at some (r,b). If r>0 no further i-decrease can occur until j=0, while getting to j=0 needs a pure-u exception that starts at i=0. So r=0. The symmetric argument from (0,b) shows that the next step must return directly to (a,0). The corresponding entries are λ(T^(2a)) and λ(U^(2b)), respectively. The determinant expansion is therefore exactly

    det H = 1 - λ(T^(2a)) λ(U^(2b)).

If dim A<N then the determinant is zero for every linear λ with λ(g)=1. In particular both pure powers survive. More strongly they are forced to be scalar multiples of g, with inverse scalar factors: if T^(2a) were not in k*g, there would be a functional with λ(g)=1 and λ(T^(2a))=0, contradicting the identity. The same for U^(2b). This elementary argument works over every field, including F2. Thus in any minimum-dimensional witness

    T^(2a)=c g, U^(2b)=c^(-1)g, c in k*.

This is a genuine integral-comparison relation, rather than a scalar numerical coincidence. It forces m^(2max(a,b))!=0.

The coordinate-box quotient k[t,u]/(t^(a+1),u^(b+1)) has dimension N and height exactly a+b+1. The compressed quotient k[t,u]/(t^a-u^b,tu^(b+1)) has dimension N-1 and height exactly 2max(a,b)+1. For b>=a reduce a nonzero monomial by t^a=u^b, increasing total degree, to its basis form. Highest basis degree is 2b. The case a>=b is symmetric (the second generator can equally be t^(a+1)u). Thus both lower bounds are attained.

For three or more axes, the prior full-box rank bound applies without exception; the box itself attains both dimension and the minimum possible height sum a_i+1. The extra cost appears precisely when the two-axis feedback corner is used to save a dimension.

No global arithmetic height inequality is asserted for Goel's model. This establishes a concrete local tradeoff that a proposed height law must account for: the minimal rank realization may hide a nilpotent-lifetime increase.
