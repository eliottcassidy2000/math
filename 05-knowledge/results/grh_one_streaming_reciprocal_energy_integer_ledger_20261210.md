# A single streaming integer ledger for the short-window GRH energy

The [short unmodulated GRH window](https://github.com/eliottcassidy2000/math/commit/2fc1e417a1442fa7ac89f373953b635eca4e3cbc) can be accumulated without retaining any sampled values and without raising the ramp order. This is an alternative to the [very sparse aggregate mark construction](https://github.com/eliottcassidy2000/math/commit/3feafdee9a446c2fc97a5412540e42a22ea280af): it processes actual prime breakpoints, but stores a **single integer energy score** per window, with constant-sized coefficient state for a fixed modulus. It reduces storage and removes interpolation, not the need to enumerate primes.

Fix a modulus \(q\), a short window \(x_-\le x\le x_+\) from the logarithmic GRH test, and \(Y=\lceil2x_+\rceil\). For ease of exact endpoints one can use neighboring dyadic powers \(x_\pm=2^{j\pm m_j}\) with \(m_j\asymp\log j\) and sufficiently large constant. Use the linear ramp \(W(u)=(1-u/2)_+-2(1-u)_+\). On reduced residues write
\[
 V_b(y)=\sum_{p\equiv b\bmod q}\log p\,[(1-py/2)_+-2(1-py)_+],\qquad y=1/x.
\]
The normalized stream has coordinates \(x^{-1/2}V_b(1/x)\). The crucial change of variable is exact:
\[
 \int_{\log x_-}^{\log x_+}
       \left\|x^{-1/2} P V(1/x)\right\|^2\,d\log x
   =\int_{1/x_+}^{1/x_-}\|P V(y)\|^2\,dy .
\]
Here \(P\) is either the identity for all characters modulo \(q\), or the rational orthogonal projector onto the [exact primitive conductor contrasts](https://github.com/eliottcassidy2000/math/commit/30315e377d4574eb7ffd47ff60b81312f77e36c5). Fourier orthogonality identifies the integral with the corresponding sum of character energies, up to a fixed factor. In particular this reciprocal-coordinate energy is piecewise quadratic and its exact cell antiderivative contains **no logarithm**.

## A bounded-bit, nonnegative cell update

Approximate each \(\log p\) by a certified rational \(\ell_p\) of common dyadic denominator \(2^B\), error at most \(2^{-B}\), with \(B=2\lceil\log_2(Y+1)\rceil\). Certified integer rounding can use Euler's range-reduced atanh series. While increasing \(x\), process the sorted merge of the breakpoints \(p/2\) and \(p\); insert all tied events together. Maintain only affine coefficients \(C_b,D_b\) of the approximated row \(\widetilde V_b(y)=C_b+D_b y\) on the current cell. An outgoing event adds \((\ell_p,-p\ell_p/2)\); an incoming event adds \((-2\ell_p,2p\ell_p)\). Initialize from the two prime prefixes at \(x_-\). Two sorted prime cursors suffice; equivalently a single ascending enumeration writes pending incoming events to a delayed stream. This does not assume a constant-memory queue for all pending primes.

For a cell \([y_0,y_1]\), let \(U=P\widetilde V(y_0)\), \(V=P\widetilde V(y_1)\). Its exact positive contribution is
\[
       E_{\rm cell}=\frac{y_1-y_0}{3}
             \bigl(\|U\|^2+\langle U,V\rangle+\|V\|^2\bigr).
\]
Clip partial cells at the rational observation endpoints. Use a single running integer \(\sum_{\rm cells}\lfloor 2^K E_{\rm cell}\rfloor\) with \(K=2\lceil\log_2(Y+1)\rceil\); divide by \(2^K\) only conceptually at the end. The inner products for the exact-conductor variant can be evaluated by summing the squared and crossed integer contrasts with their fixed rational norm denominators. All per-cell arithmetic is exact. The state consists of two moments per reduced residue plus the accumulating integer, each with \(O_q(\log Y)\) bits for dyadic observation endpoints of height \(O(\log Y)\); there is no product of all the prime denominators. Decreasing \(y\) rather than increasing it changes only the order in which each cell's endpoints are passed to the formula.

## Why the same criterion survives

In the normalized stream the approximation of \(\log p\) changes the residue vector in Euclidean norm by \(O(Y2^{-B}/\sqrt{x_-})\), using \(|W|\le3\) and the triangle inequality over primes. Projection does not increase this norm. On a short logarithmic window this is exponentially small in the center, and hence negligible for either the \(L^2\)-norm upper bound on GRH or the positive exponential growth off the line. There are \(O(Y)\) cells, so rounding their nonnegative contributions changes the energy by \(O(Y2^{-K})=O(Y^{-1})\). The resulting one integer score, normalized by \(2^K\), therefore has the same positive exponential rate off the line and is \(O_q(1+L)\) on GRH. Subexponential boundedness on any unbounded subsequence still detects the relevant GRH. The arithmetic cancellation bound itself is unchanged and open.
