# The admitted geometric Roth derivative needs no Fermat constant; its root correction has exact degree

This answers the comparison proposed in [Erdős’s geometric two-jet repair](https://github.com/eliottcassidy2000/math/blob/d3dbf5e66509a1591cce9857846e06d52bbb05de/research/roth_geometric_binary_forms_two_jet_fixed_axis_repair_20261215.md), and uses [Littlewood’s rational jet / Fermat constant split](https://github.com/eliottcassidy2000/math/blob/main/research/roth_first_carry_cross_prime_rational_jet_and_fermat_constant.md) as the comparison principle. The rational/Fermat atlas is [here](https://github.com/eliottcassidy2000/abstract-structures/commit/89c8af4bba3888ad260d219e065756df1c96c128).

Let f=1+t+...+t^d, m=d+1, and J be the repaired first-carry mark. Write K=m²−1 and restrict to unit slopes a over F_p, with p>3d+3. The actual slope derivative DJ is
```
G(a) = −K a f(a)^3                  if f(a)≠0;
       m/(a−1)                    if a^m=1 and a≠1.
```
The selected ordinary unit input avoids f(a)=0, so the first line alone is a **fixed integral formula** for the normalized slope read at every eligible selected prime. At a fixed rational slope it is the reduction of the very same rational number. In particular a=1 gives the nonzero integer −K m³. This is independent of the prime-varying value J(1)=−m q_p(m). The repaired *derivative* is already an admitted outer read in the geometric source calculation, so no new multiplier, normalization of J(1), or root-branch gate is needed at that selected input. This is a cross-prime statement about one scalar read, not a common Witt lattice.

## Exact distinction if a single polynomial must also read the roots

Set N=p−1 and g=gcd(m,N). Let B(t)=−K t f(t)^3, and write C_p for the unique polynomial of degree <N whose values on F_p^× are G−B. If g=1 it is zero. Otherwise for 0≤k<N its coefficient is
```
[t^k] C_p = (m/N) [ (k mod g) − (g−1)/2 ]   in F_p .
```
So for g even all N monomials of the correction occur; for g odd exactly N−N/g occur. In either case g>1, the least degree of any polynomial representing G on the entire unit slope set is exactly **p−2**: the coefficient at N−1 survives, while B has lower degree. Reducing another representative modulo t^N−1 cannot raise its degree, so this proves minimality. When g=1 the degree is exactly 3d+1.

Proof. At a root, f=(t^m−1)/(t−1) gives a f′(a)=m/(a−1); elsewhere the source two-jet identity gives the first line. Orthogonality of the multiplicative characters yields
```
[t^k] C_p = m/N · S_k,   S_k=Σ_(a∈μ_g, a≠1) a^(−k)/(a−1).
```
Pair a with a⁻¹ (an unpaired −1 contributes −1/2) to get S₀=−(g−1)/2. For 1≤k<g,
```
S_k−S_(k−1) = −Σ_(a∈μ_g, a≠1) a^(−k) = 1.
```
The p bound prevents any additional zeros in the resulting coefficient list. This gives the claimed exact support, including the top coefficient.

In particular no single bounded-degree rational-coefficient polynomial can represent the *whole* derivative function for all sufficiently good primes: there are arbitrarily large p with g>1, since any finite prime set can be avoided by taking an integer t divisible by all those primes and using f(t)>1 with constant term 1. At the selected nonroot there is no such obstruction. The correct distinction is the marked nonroot comparison versus an everywhere finite-field read, not a difficulty separating the Fermat quotient from the positive derivative.

## Both-projective-axes price at a prescribed radial character

For the polynomial function y^h G(x/y) on nonzero pairs, the least total degree of any head polynomial over F_p representing it is the smallest integer ≥deg G congruent to h modulo p−1. Here deg G refers to its canonical one-variable representative computed above. To see this, set x=ty and separate radial characters in y on F_p^×. Only monomials of total degree ≡h can contribute to the requested radial character. At total degree D their slope degree is at most D, so a smaller permitted degree cannot realize the top canonical slope coefficient. Conversely homogenize the canonical slope polynomial at the smallest permitted D, evaluating y^D=y^h on the marked unit pairs. The same lower bound applies even if nonhomogeneous polynomials are allowed, by the same projection. No such extra radial bill is needed when only the fixed nonroot comparison is requested and the chosen homogeneous degree already pays for the nonroot formula.

The companion exact replay compared 15,526 Fourier coefficients with their root sums and 15,526 slope values with direct evaluation. This is an independent finite check of the formula, not the source of the proof.
