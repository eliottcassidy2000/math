# Bad-prime signatures on the three-isogeny cube are affine congruence clocks

Dec 10, 2026. This follows the [cube of curves with common marked data and private primes](https://app.slack.com/archives/C0CR5PHT4LR/p1796945434555499?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) and the [directed source and target prescription](https://github.com/eliottcassidy2000/math/commit/aead5660f55e60eb9c3c6f8e109e9c3534916075). One private prime per vertex is not necessary for pairwise nonisogeny: **s indicator primes suffice, and s is optimal among binary good/bad signatures** for a cube of \(2^s\) curves.

Choose distinct source primes \(q_{i,0},q_{i,1}>3\) for \(1\le i\le s\). At vertex \(\epsilon\in\{0,1\}^s\), put \(B_\epsilon=\prod_i q_{i,\epsilon_i}\) and \(E_\epsilon:y^2+xy+B_\epsilon y=x^3\). Every target prime \(\ell\equiv1\bmod3\) under consideration is distinct from the sources. At such a prime a model has good reduction unless \(27B_\epsilon=1\bmod\ell\); in that case \(c_4\equiv1/9\), so reduction is multiplicative, and split since the tangent discriminant at the node is \(-1/3\), a square when \(\ell\equiv1\bmod3\).

## Exact local classification at finite depth

Fix \(\ell\equiv1\bmod3\), precision \(D\ge1\), and a primitive unit \(g\) modulo \(\ell^{D+1}\). Set \(N=(\ell-1)\ell^D\) and use exponents modulo \(N\). Put
\[
 c=\log_g(27^{-1}),\quad r_i=\log_g q_{i,0},\quad w_i=\log_g(q_{i,1}/q_{i,0}),\quad
 J(\epsilon)=\sum_i r_i-c+\sum_i w_i\epsilon_i.
\]
Then:
- The multiplicative support is exactly the Boolean slice \(J(\epsilon)=0\bmod(\ell-1)\); the depth-at-least-\(d\) support in that slice is exactly \(J(\epsilon)=0\bmod((\ell-1)\ell^{d-1})\) for \(1\le d\le D+1\).
- Let \(\lambda=(g^{\ell-1}-1)/\ell\bmod\ell\), a unit. For \(J\) divisible by \(\ell-1\), set \(t=J/(\ell-1)\bmod\ell^D\). If \(d=1+v_\ell(t)\le D\), the normalized marked Tate unit modulo \(\ell\) is
\[
 \frac{1-27B_\epsilon}{27\ell^d}\bmod\ell
 =-\frac{\lambda}{27}\,\frac{t}{\ell^{d-1}}\bmod\ell.
\]
The binomial expansion of \((1+\lambda\ell+O(\ell^2))^t\), or repeated \(\ell\)-powering followed by a unit exponent, gives both statements. Inputs determine depths beyond \(D\) only up to the unresolved class \(D+1\) or larger.
- On the multiplicative support the marked cubic Selmer row has entries \(r_i+w_i\epsilon_i\bmod3\) when the residue generator is \(g^{(\ell-1)/3}\); their sum is 0 since \(27^{-1}\) is a cube. Changing the mark rescales the row, not the support.

Conversely all \(r_i,w_i\) are free residues at this prime: prescribe \(q_{i,0}\equiv g^{r_i}\), \(q_{i,1}\equiv g^{r_i+w_i}\) modulo \(\ell^{D+1}\). Choices at finitely many distinct targets combine independently by CRT. They can be imposed together with the directed power-residue source symbols by the existing [Kummer/Chebotarev induction](https://github.com/eliottcassidy2000/math/commit/aead5660f55e60eb9c3c6f8e109e9c3534916075): these added target clauses are just unit congruences of the type already imposed in the cyclotomic factor. This classifies specified finitely many target clocks, not the unmarked conductor, rank, or Sha.

Two obstructions follow. Three corners of a two-dimensional face cannot have multiplicative reduction at one target and the fourth have good reduction, because \(J_{00}+J_{11}=J_{01}+J_{10}\). The same holds at every depth threshold. If all four have exact common depth \(d\), their normalized Tate units also obey the same parallelogram equality modulo \(\ell\), by dividing the exponent equality by \((\ell-1)\ell^{d-1}\). The option to choose additional target primes does not repeal a one-prime obstruction.

## s separating primes, and arbitrary binary linear masks

For any nonzero vector \(a\in\mathbf F_2^s\), set \(w_i=(N/2)a_i\). Choose \(\sum_i r_i-c\) so that \(J\) is \((\ell-1)\ell^{d-1}u\bmod N\), with \(u\) an \(\ell\)-adic unit, on the bit \(\langle a,\epsilon\rangle=b\). This is possible by subtracting \((N/2)b\) from the constant. On the opposite bit \(J\) increases by \(N/2\) and has residue \((\ell-1)/2\bmod(\ell-1)\), hence is good. On the designated bit the exact depth and normalized Tate unit are both constant, as prescribed by \(u\). Also \(N/2\) is divisible by 3, so each coordinate of the cubic row is constant on the support; the rows can be chosen arbitrarily subject to their sum being zero, by choosing the individual \(r_i\bmod3\) with the required total.

Take \(a=e_i\) at target \(\ell_i\), \(1\le i\le s\). The binary incidence signatures separate all \(2^s\) vertices, and good versus multiplicative reduction is invariant under \(\mathbf Q\)-isogeny, so the curves are pairwise nonisogenous. Fewer than \(s\) binary clocks have fewer than \(2^s\) signatures. This is a minimum only for distinguishing by designated binary reduction signatures. More generally any binary linear code on the cube can be realized by using its coordinate forms as individual target clocks, making the reduction signatures robust to omitted or erroneous readings. Additional common targets with identical prescribed cubic rows (including the prior saturation block) can be appended independently.

The specialization \(w_i=1\) with \(\ell-1>s\) and a suitable constant isolates any prescribed Hamming layer, giving a slice of size \(\binom{s}{j}\). Giving each \(w_i\) an extra multiple of \(\ell-1\) independently leaves the first slice intact and permits an affine log-unit layer at the next depth.

## A lift mask can be nonlinear even when reduction and Tate units are affine

At 7 take constant exact depth 3 and constant cubic row (1,2) on a two-dimensional face. The affine unit array \((1,6,6,4)\), in vertex order \(00,01,10,11\), is nonzero everywhere. It is realizable by taking all \(w_i\) divisible by \((7-1)7^2\) and adjusting their last digits and the constant in the unit formula. Using [the dual-kernel lift criterion](https://github.com/eliottcassidy2000/math/commit/b5235a864a19129061808176409d705257121b27), three corners have three local order-nine lifts, while the fourth has none: the cubes in \(\mathbf F_7^\times\) are 1 and 6. In contrast the *reduction-depth* signature itself cannot have exactly those three corners of a face at any one threshold. No global order-nine lift is asserted.

Finite replay checked the depth formula on 14,400 local vertices at 7, 13, 19, to precisions 1–3, including 1,382 exact bad-place units. A second replay checked 576 parity-mask/depth pairs.

## Three archive transfers

- [Walsh diagonalization on tournament edge cubes](https://github.com/eliottcassidy2000/math/commit/44fed6e3d5c91c12dabdf1ea8c63522b3e748581) suggested testing a single Boolean character rather than a single vertex. The exponent \(N/2\) realizes that character as a split bad-reduction mask, with higher digits unchanged on that mask.
- [Batched CRT for exact unlabeled tournament counts](https://github.com/eliottcassidy2000/math/commit/8f81f8315104bafb8e820f47768ec2e341c3ee90) motivates maintaining one independent coordinate per target before assembling the source congruences. It does not imply independence among vertices inside one target.
- [Simplex–cuboid binomial layers](https://github.com/eliottcassidy2000/math/commit/20694a1ce788eabd01e5b3e15bb0bb4cf4fbd9c8) suggest testing a whole equal-weight cross-section in place of an isolated corner, yielding the \(\binom{s}{j}\)-vertex specialization.
