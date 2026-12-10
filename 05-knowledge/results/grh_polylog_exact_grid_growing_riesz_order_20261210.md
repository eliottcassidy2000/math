# Only polylogarithmically many exact marks per GRH energy window

2026-12-10. Combines [Gauss's fourth-power integer readout](https://github.com/eliottcassidy2000/math/commit/1f9925350145c31df780ccb1f34e54c8910c46ed) and [fixed logarithmic-width zero detection](grh_log_width_and_rightmost_zero_window_20261210.md). Raising the Riesz order with height makes a far sparser grid possible without losing exponential detection. This is a criterion, not a proof of its arithmetic upper bound.

Fix a modulus \(q\). At large centers \(T=j_0\log2\) there is a test using \(O(T(\log T)^2)\) integer abscissae near \(\log x=T\), exact nonnegative rational marks only, detecting GRH for the primitive characters of conductors dividing \(q\). In particular if a character has off-line exponent \(a_*=\sup_\rho(\Re\rho-\tfrac12)>0\), the test sum for its full residue-class vector has exponential rate at least \(2a_*\) at **every** center, and exactly twice the largest such exponent over the family when it is positive. On GRH the test sum is polynomial in \(T\). An upper bound \(\exp(o(T))\) even on any unbounded subsequence is equivalent to GRH for the family. The number of marks does not count the work of forming the prime products.

## 1. A variable-order ramp still sees each fixed zero

For an integer \(r\ge1\) use
\[
 W_r(u)=(1-u/2)_+^r-2(1-u)_+^r,\qquad
 F_r(t)=e^{-t/2}\sum_n\Lambda(n)\chi(n)W_r(ne^{-t}).
\]
Its Mellin factor is \((2^s-2)r!/[s(s+1)\cdots(s+r)]\). It vanishes at the pole coordinate \(1\) and has no other cancellation on \(0<\Re s<1\). The whole family \(r\ge1\) has a uniform absolutely summable coefficient majorant on the nontrivial zero stream: for \(\Re\rho>0\), the factors \(j/|\rho+j|\le1\) for \(j\ge2\), leaving \(O(1/|\rho(\rho+1)|)\) times multiplicity. On a fixed zero the coefficient magnitude is \(\asymp_\rho r^{-\Re\rho}\), by the product and the harmonic sum. Thus subexponential order growth never kills a fixed target residue exponentially.

For clarity the explicit formula is uniform on the orders used below. Integrate the Mellin expression times \(-L'/L\) and move to \(\Re s=-1/4\), crossing the nontrivial zeros and \(s=0\); the pole at 1 is canceled. On that vertical line the \(j\ge2\) factors cost at most \(\prod_{j=2}^r j/(j-1/4)\ll (r+1)^{1/4}\), and the remaining two factors make the vertical integral absolutely convergent against \(O_\chi(\log(2+|\Im s|))\) from the functional equation. At 0 the residue is \(O_\chi(1+t+\log(r+1))\) before multiplying by \(e^{-t/2}\), because the pole factor \(r!/[s(s+1)\cdots(s+r)]\) has constant coefficient \(-\sum_{j\le r}1/j\). The move can use the usual zero-avoiding horizontal heights; along them the bound by the first two rational factors, times \(O((r+1)^{1/4})\), is enough to let the heights tend to infinity for each order. This gives error \(O_\chi((1+t+\log(r+1))e^{-t/2}+(r+1)^{1/4}e^{-3t/4})\). Also \(|W_r|\le3\), so prime powers cost \(O(1)\) in the normalized stream uniformly in \(r\).

Consequently the fixed logarithmic width argument applies unchanged to \(F_{r(T)}\) for the polynomially growing orders below: its two inputs are the uniform coefficient majorant and a chosen coefficient of magnitude \(e^{-o(T)}\). The Gaussian test, left-hand edge error and sharp positive-time envelope are then uniform in the changing order. This gives the same exponential lower bound for the prime-only stream off the critical line. Under GRH the uniform coefficient majorant gives \(O_\chi(1)\).

## 2. Interpolate in \(x\), not in \(\log x\)

Keep dyadic shells \([2^j,2^{j+1}]\) meeting \([e^{T-C\log T},e^{T+C\log T}]\), extending the window by at most a bounded amount at each end. In shell \(j\), place \(M_j\asymp j\log(j+2)\) equal-mesh integer abscissae, e.g. \(2^j+\lfloor i2^j/M_j\rfloor\), \(0\le i\le M_j\). Use a single order \(r\) at all those abscissae with \(r\log\log T\sim 16T\). This can use just integer bit lengths: write \(\ell(n)=\lfloor\log_2 n\rfloor+1\), take \(M_j=j\ell(j+2)\) and \(r=\lceil16j_0/\ell(\ell(j_0+16))\rceil\). The shell bounds also can use an integer multiple of \(\ell(j_0+2)\), chosen to cover the stated window.

Use the prime-only stream now, and let \(A_r(x)=x^{r+1/2}F_r(\log x)\). It is a sum of translated positive-part powers of degree \(r\), with weights of magnitude at most \(2\log p\). Partition the mesh in each shell into blocks of between \(r\) and \(2r\) mesh intervals (the last remainder can be merged). Interpolate the exact values of \(A_r\) at all the nodes of one block with a polynomial of degree at most \(2r\). For a block of length \(H\) starting at \(x\), this interpolation exactly reproduces all summands whose knots \(p,p/2\) lie outside the block. There are only \(O(H+1)\) interior knots even if counted by integer locations, and each such truncated power is \(O(H^r)\) there. The interpolation operator has norm \(e^{O(r)}\): with \(d+1\) nodes and adjacent distances \(\gg H/d\), a Lagrange basis denominator is bounded below by \((cH/d)^d i!(d-i)!\). Therefore the normalized interpolation error is
\[
 \ll e^{O(r)} (H/x)^{r+1}x^{1/2}\log x .
\]
Here \(H/x\ll r/(T\log T)\) and \(\log(x/H)\ge\log\log T+O(1)\). Thus the bound is \(e^{-cT}\), whereas the Lebesgue cost \(e^{O(r)}\) is subexponential. Across one block \(x^{r+1/2}\) changes by at most \(\exp(O(rH/x))=e^{o(T)}\), so the normalized interpolant has supremum at most \(e^{o(T)}\) times the largest normalized sample. This implies that every window lower bound from Section 1 must be seen on the discrete samples with the same exponential rate. The upper bound is immediate on the samples from Section 1. There are \(O(\log T)\) shells each using \(O(T\log T)\) nodes. No prime-gap or short-interval prime bound is used in the interpolation.

## 3. Integer comparisons suffice at the nodes

The unsigned integer exponents for each reduced class come from the signed weight
\[
 (2x-p)_+^r -2^{r+1}(x-p)_+^r
\]
in a rational prime product, one product \(P_a(x)\) for each reduced residue class \(a\bmod q\). Take \(b_a(x)=\lfloor\log_2 P_a(x)\rfloor\) by exact comparison of integers after clearing denominators. Up to the common constant \(\log2\), a normalized class reading is \(b_a(x)/(2^r x^{r+1/2})\) with rounding error \(O(1/(2^r x^{r+1/2}))\). Use the sum of
\[
 \frac{\sum_{a\bmod q,\ (a,q)=1} b_a(x)^2}{4^r x^{2r+1}}
\]
over the grid, a nonnegative rational number. Finite Fourier transformation on the reduced residue group transfers the upper and lower bounds for characters to this vector; imprimitive characters differ from their primitive primes-only streams only at finitely many primes, with uniformly bounded weights and exponentially small normalized contribution. The grid has subexponentially many terms, so the sum and maximum have the same positive exponential rate. This proves the exact discrete test with only polylogarithmically many sample sites in a short logarithmic window of \(x\).
