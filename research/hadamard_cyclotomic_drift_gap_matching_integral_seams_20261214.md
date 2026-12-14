# Matching upper bounds for every wholly cyclotomic drift depth

The [integral drift criterion](https://github.com/eliottcassidy2000/math/commit/6393f0ad4e8055e53f2481d1bbb35811fc6af684) gives a lower bound of order m^(-1/j) on a residue requiring polynomial drift degree j>0. It is sharp for every wholly cyclotomic binary motif. For fixed B and as m grows on any such residue,
```
optimal density − m/B(1) = Θ_B(m^(-1/j)).
```
The construction applies to all sufficiently large m, not only a subsequence. It uses a bounded positive seam polynomial followed by an **integral** cyclic inverse.

Put h=B(1), L a common root period, D=D_(j+1) from the degree test, and E=B/D. Write c₀=D(1), g=E(1), r=m/g∈Z. Choose a fixed polynomial Q∈Z[z] such that E Q is coefficientwise nonnegative and gcd(Q(1),c₀)=1. This is possible even if E has negative coefficients: take Q=(a+z)^t with a=c₀ (or a=1 if c₀=1) and take t sufficiently large. Every cyclotomic factor other than z−1 is positive for nonnegative real z, so the homogenization of E(az) is strictly positive on the compact unit simplex, including its endpoints. In degree t+deg E the coefficients of (1+z)^t E(az), divided by the corresponding binomial coefficients, converge uniformly to this homogenization on the coefficient mesh. Indeed the normalized coefficient for a monomial of degree i in E(az) is a ratio of products of falling factorials, uniformly approaching x^i(1−x)^(deg E−i). All coefficients are therefore positive for large t. Rescaling z back yields the claimed Q. Its value (a+1)^t is coprime to c₀.

Choose N≡1 mod L. Multiplication by D on Z[z]/(z^N−1) has image exactly the integral vectors whose coordinate sum is divisible by c₀. Inclusion is evaluation at 1; the index is exactly c₀ because the determinant has absolute value |∏_(D(ζ)=0)(ζ^N−1)|=|∏(ζ−1)|=D(1), with multiplicities. Choose 0≤c<c₀ so that rN+cQ(1)≡0 mod c₀. Thus there is a unique integral period vector x solving
```
D x ≡ r(1+z+…+z^(N−1))+cQ   (mod z^N−1).
```
Multiplying by E makes the actual cover slack exactly cEQ, cyclically reduced, coefficientwise nonnegative and of bounded total mass independent of m,N.

**The integral lift stays nonnegative.** At the trivial frequency the mean is m/h+cQ(1)/(c₀N). On nonconstant frequencies the right-hand side has bounded values independent of m,N. At a root of D of multiplicity t the reciprocal Fourier multiplier is bounded by constant times distance^(-t). Because N≡1 mod L, the grid misses every root by at least 1/(LN) in angular units. The sum over frequencies near that root is O_B(N^t) for t≥2 and O_B(N log N) for t=1. The maximum multiplicity of D is j+1≥2, so Fourier inversion gives a uniform deviation O_B(N^j) from the mean. Take the largest N≡1 mod L below a sufficiently small B-dependent constant times m^(1/j). Then every coordinate is nonnegative, and the excess mean is O_B(1/N)=O_B(m^(-1/j)). Combine with the zero-slack drift lower bound.

For (1+z)(1+z³)(1+z⁹), odd multiplicity therefore has exactly square-root-scale excess, while multiplicity 2 mod 4 has inverse-linear excess. In the linear case the correction polynomial may depend on nontrivial mixed factors: simply dividing the recurrence or satisfying the sum congruence over the rationals would not guarantee a positive seam.
