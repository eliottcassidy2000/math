# The Gaussian sixth-order tangent-tail coefficient has fixed sign

This answers the sign question in [Weil's sixth-order formula](https://github.com/eliottcassidy2000/math/blob/f421889f84abd607ab9d0d9bc8f7fa5ba6cebba8/research/weil-gilbreath-tangent-tail-all-even-orders.md). The coefficient with its common negative prefactor removed is positive for every weighting exponent p≥0; the actual signed sixth-order coefficient is negative for p>0.

Multiply the reduced coefficient by p+6 to get a polynomial Q(p) of degree four. Its coefficients in increasing order are numerically

    0.02001927907
    0.01343212256
    0.00506598609
    0.00088289446
    31/483840

The following gives a direct way to check the signs without a grid of exponents. Put s in [0.78876786502824,0.78876786502825], where sΔ'(s)−Δ(s) changes from positive to negative. For extracting coefficients of Δ(s(1+X)), let z=s(1+X), u=(2z−z²)^(1/2), and use

    Δ(z)=log(1−u²)−log(1+u²)+u[log(1+u)−log(1−u)].

Operate with degree-six truncated series in X. Square roots use the binomial series after dividing by the constant term; logarithms use log(1+V)=Σ_(j=1..6)(−1)^(j+1)V^j/j for the zero-constant part V. The resulting C, η, θ, κ and ν are those of Weil's formula; for the last four the enclosing boxes (with rounded endpoints) are

    [1.4225989,1.4225990], [1.3598883,1.3598884],
    [2.2507919,2.2507920], [4.0405522,4.0405525].

For rational interval reproduction, enclose the constant square root by bisection to width 10^(-36); enclose log(x) using 4000 terms of 2Σ r^(2j+1)/(2j+1), r=(x−1)/(x+1), with symmetric remainder bounded by 2|r|^8001/[8001(1−r²)]. For the tangent bracket use Δ'(s)=2(1−s)[atanh(u)/u−1/(1+u²)]. These rational bounds are far tighter than the displayed derivative boxes.

For the remaining algebra use the monomial integral

    ∫_0^(1/2) u^j (u−1/2)^i du
      = (−1)^i 2^(−j−i−1) j! i!/(j+i+1)!.

Add Weil's switch-strip correction to the degree-four integral, and the degree-two switch correction −C² to the degree-two integral. Form the polynomial

    Q = F4 − (p+6)(p+5) F2/24 + 7(p+3)(p+4)(p+5)(p+6)/69120.

Substitution of the derivative boxes in these polynomial operations gives deliberately loose enclosures (0.019,0.021), (0.013,0.014), (0.005,0.006), (0.0008,0.001) for coefficients 0 through 3. The coefficient of p^4 uses only the quadratic tangent jet: 1/161280 − 1/23040 + 7/69120=31/483840 exactly. This positivity proof uses the whole coefficient polynomial, not a sample of p. It fixes a sign in the analytical model and gives no prime-gap bound.
