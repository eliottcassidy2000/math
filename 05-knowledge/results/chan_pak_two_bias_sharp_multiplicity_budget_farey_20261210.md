# Sharp two-bias multiplicity budget: count primitive rays, not lattice points

2026-12-10. Improve [Gauss's fixed-excess interpolation](https://github.com/eliottcassidy2000/math/commit/bf23745b7c51427463bffb757757e9b354e0a16b) for exactly two biases. Fix \(k\ge2\) cycles and put \(h_*=\lfloor(k-2)/2\rfloor\). The least extra-label budget \(L\) per setting that recovers all occupancy channels of every formal fixed-\(k\) ledger, uniformly over weights, is **exactly**
\[
 L_*=\min\left\{L\ge0:\sum_{d=2}^{L+2}\varphi(d)\ge h_*+1\right\}
      =\frac{\pi}{\sqrt3}\sqrt{h_*}+O(\log(2+h_*)).
\]
This is an interpolation budget for the channels, not reconstruction through the [geometric kernel](https://github.com/eliottcassidy2000/math/commit/e71a267b), nor a lower bound for any one fixed small weight or for individual tournament boards.

## Upper bound

In the full-support parity channel, normalize by the forced multiplicities as in Gauss: the unknown polynomial is homogeneous of degree \(h\le h_*\) in \(y_1=m_1^2,y_2=m_2^2\). Divide its observed value by \(y_2^h\). This is univariate interpolation at the exact positive rational values \((m_1/m_2)^2\). Replacing \(m_1,m_2\) by their primitive representatives preserves the point and only saves labels. For a primitive pair with sum \(d\), there are \(\varphi(d)\) ratios, since \(\gcd(m_1,d-m_1)=\gcd(m_1,d)\). The total ray count in the budget is the stated sum. Pair-swapped settings can be obtained by swapping the two bias variables in the polynomial. Single-support channels require no multiplicity interpolation: only occupancy \(k\) occurs.

For the estimate, primitive positive pairs of sum at most \(X\) have count
\(\sum_{j\le X}\mu(j)\binom{\lfloor X/j\rfloor}{2}
 =3X^2/\pi^2+O(X\log(2X))\), by expanding the binomial, summing the harmonic error, and using \(\sum\mu(j)/j^2=1/\zeta(2)\). Inversion gives the error displayed above.

## Sharp even for formal ledgers, at a sufficiently large weight

Suppose at most \(h_*\) rays are visible. Choose a nonzero homogeneous polynomial \(W(y_1,y_2)\) of degree \(h_*\) vanishing at all those rays: multiply their distinct linear equations and pad with a power of \(y_2\) if necessary. Set \(h=h_*\). Choose baseline \((\epsilon_1,\epsilon_2)=(1,1)\) for even \(k\) and \((1,2)\) for odd \(k\). Thus each monomial \(w_a y_1^{a_1}y_2^{a_2}\) of \(W\) represents an occupancy \(r_i=\epsilon_i+2a_i\).

Let \(z_i=x_i^2\) and take
\[
 G(z_1,z_2)=z_1^{3h+1}z_2^{3h}(z_1-z_2)^D
\]
with \(D\) even and at least \(\max_{1\le r<k}2r(k-r)\). We realize the entire full-support readout
\[
 x_1^{3\epsilon_1}x_2^{3\epsilon_2}
 m_1^{\epsilon_1}m_2^{\epsilon_2}G(z)W(y)
 \ +\ \text{its simultaneous swap of the two biases}.
\]
It vanishes in every affordable setting, including the swapped term since the affordable rays are closed under swapping. It is not identically zero: in the odd \(k\) case its summands have different bias parities; in the even \(k\) case the ratio \(G(z_1,z_2)/G(z_2,z_1)=z_1/z_2\) is nonconstant, so they cannot cancel as polynomials in separate bias and multiplicity variables.

Here is a slot lift proving realizability. For occupancy \((r,k-r)\) specify the desired restriction by dividing the corresponding contribution above by
\(\binom kr m_1^r m_2^{k-r}x_1^{3r}x_2^{3(k-r)}\).
Equivalently for the unswapped contribution it is \(w_a G(z)z_1^{-3a_1}z_2^{-3a_2}/\binom kr\), plus any corresponding swapped contribution. These are polynomials divisible by \((z_1-z_2)^{2r(k-r)}\), of a common degree independent of \(r\). Assign zero to the other occupancies, and note consistency under label swapping.

To interpolate these restrictions in the \(k\) original slots \(u\), treat each unordered size split once. Write the desired restriction as \((z_1-z_2)^{2r(k-r)}H(z_1,z_2)\). Sum over size-\(r\) subsets \(T\) the polynomial
\[
 \prod_{a\in T,\ b\notin T}(u_a-u_b)^2\,
 H\!\left(\frac{\sum_{a\in T}u_a}{r},\frac{\sum_{b\notin T}u_b}{k-r}\right).
\]
On any two-value input, the product can survive only if a full value group occupies \(T\) and the other full group its complement. Therefore other size splits give zero, and the named split gives exactly its prescribed restriction. For \(r=k-r\) both groups are counted and \(H\) is symmetric; divide by two. On an all-equal input even these lifts vanish. Summing the lifts gives one homogeneous symmetric formal ledger. This proves that no smaller budget works uniformly, rather than only a dimension obstruction for unrestricted interpolation coefficients.

## Archive draws

- [Pooled quartet capacity](https://github.com/eliottcassidy2000/math/commit/33f4571e): count genuinely different constraints across several budgets.
- [Signed rectangle reduction](https://github.com/eliottcassidy2000/math/commit/718b5d1c): quotient a chart by the equivalences that leave the readout unchanged.
- [Level-108 reader replay](https://github.com/eliottcassidy2000/math/commit/8830b57c): isolate an exact graded readout before testing whether other channels can mimic it.
