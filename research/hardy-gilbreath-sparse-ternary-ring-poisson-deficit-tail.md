# Sparse ternary rings have a Poisson deficit with a dyadic heavy tail

[Hadamard's uniform-input extinction law](https://github.com/eliottcassidy2000/math/blob/dd915a8015046040419ce150279ed40f46a6f7e5/research/hadamard-gilbreath-ternary-dyadic-ring-extinction-distribution.md) gives geometric slack below the sharp N-tick deadline. Sparse inputs give a different law: the slack has a 1/j tail with exact dyadic modulation, not a geometric tail.

Let (N=2^k). Independently at each site put a 1 with probability asymptotic to `lambda/N` and a 2 with probability asymptotic to `mu/N` (or, including zero parameters, assume N times those probabilities converges to lambda and mu). Otherwise put 0. Write T_N for extinction and D_N=N−T_N. For eta≥0 define V_eta as the order at z=0, over F_2, of
```
sum_(i=1)^K (1+z)^(U_i),    K~Poisson(eta),
```
where the U_i are independent uniformly random 2-adic positions. The empty sum has infinite order. No 2-adic analysis beyond residues is needed: for each degree bound, use U_i modulo the next power of two and the resulting finite polynomial. Then the limiting law D satisfies
```
Pr(D>=j) = Pr(V_lambda>=j) - exp(-lambda)
             + exp(-lambda) Pr(V_mu>=j),       j>=0.
```
The atom at infinity is exp(−lambda−mu). More precisely the finite part has the tail
```
Pr(D>=j, D<infinity)
 = [exp(-lambda) lambda^2 + exp(-lambda-mu) mu^2]/2
       * 2^(-ceil(log_2 j)) + O_(lambda,mu)(j^(-2)),       j>=1.
```
In particular if either intensity is positive, the finite part has infinite mean. The average of min(D,H) on that part (without renormalizing its total mass) grows as `[exp(-lambda)lambda^2+exp(-lambda-mu)mu^2] log_2(H)/4 + O(1)`.

## Proof

On a dyadic binary ring, encode a row by a polynomial over F_2 modulo x^N−1=(x−1)^N. The difference step multiplies by x−1 up to shift, so the deficit from the N-tick deadline is the initial order at x=1. For a nonzero ternary parity row the original extinction time is its parity extinction time, by the [exact ternary ring law](https://github.com/eliottcassidy2000/math/blob/f781d731da23bfcda4aa3d020600940f7e75ed7f/research/gauss-gilbreath-cap-two-periodic-exact-extinction.md). For the all-even row test the binary row obtained by halving instead. At any fixed degree bound j, choose a dyadic m>=j. The counts of occupied positions in each residue class modulo m converge to independent Poisson variables of means eta/m. The all-even branch has probability tending to exp(−lambda) and (conditionally) the same argument applies to the 2s with eta=mu. This yields the displayed mixture, with the empty first branch subtracted before using the second. Uniform 2-adic positions are almost surely distinct in a finite nonempty list. At a large enough dyadic modulus they give distinct monomials in x, so the polynomial in z=x−1 is nonzero modulo that power; consequently V_eta is infinite only for the empty list.

At dyadic m, order at least m means every residue bin has an even count: the basis polynomials `(1+z)^r` for 0<=r<m are triangular and independent modulo z^m. Thus
```
Pr(V_eta>=m) = exp(-eta) cosh(eta/m)^m.
```
For exactly two points the order is exactly 2^s, where s is their first differing binary place (starting at zero). Factoring the difference of the two powers and reducing modulo the next dyadic power proves this, or use that the first nonzero binomial coefficient of `(1+z)^d−1` is in degree 2^v2(d). Two independent 2-adic positions first agree for at least s bits with probability 2^(-s). The two-point part consequently contributes exactly `exp(-eta) eta^2/2 * 2^(-ceil(log_2 j))` above threshold j. All nonempty cases with at least three points contribute O_eta(j^-2): apply the dyadic formula at the largest dyadic m<=j and subtract both the empty and the two-point probabilities there, using `cosh(eta/m)^m=1+eta^2/(2m)+O_eta(m^-2)`. This proves the tail in each mixture branch. The truncated sum follows by grouping j between consecutive powers of two, where each full block contributes exactly 1/2 to the sum of `2^(-ceil(log_2 j))`.

This is a qualitative change of scaling even within the synthetic ring model. It asserts neither sparse parity on actual prime gaps nor a bound for the prime-2 wall.
