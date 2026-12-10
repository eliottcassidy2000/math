# Mixed powers: one Fourier clock per rail and a dyadic square exception

2026-12-10. Extends the [wild prime-power phase theorem](wild_prime_power_density_sharp_phase_regularity_20261210.md) to arbitrary powers (possibly different on every rail), and isolates exactly why replacing cubes at 3 by squares at 2 breaks the naive analogy.

Let \(F=\sum_{i=1}^n a_iX_i^{e_i}\) with nonzero \(a_i\in\mathbf Z_p\), independent uniform \(X_i\), integer \(e_i\ge2\). Put \(v_i=v_p(a_i)\), \(S=\sum_i 1/e_i\), \(D=\operatorname{lcm}(e_1,\ldots,e_n)\). The primitive-frequency band of conductor \(m\) vanishes exactly when some rail strikes it according to this table, where \(j=m-v_i\).
 
| Rail | Its zero conductors \(j>0\) |
|:--|:--|
| Odd \(p\) and \(\gcd(e_i,p-1)>1\) | none |
| Odd \(p\) and \(\gcd(e_i,p-1)=1\) | \(j=1\bmod e_i\) |
| \(p=2,\ e_i=2\) | \(j=1\) only |
| \(p=2,\ e_i\ne2\) | \(j=1\bmod e_i\) |

Each progression starts at positive \(j\). Haar means the shifted rays cover all \(m\ge1\). A finite residue table means the shifted progressions cover all \(D\) residue classes eventually; isolated strikes cannot help here. Otherwise there are periodically repeated full unblocked bands, and the exact \(L^2\)-Sobolev threshold is \(s<S-1/2\). In particular, \(2\)-adic finite square sums are **never Haar and never determined by any finite residue table**, even if their image is onto.

## Scalar proof

Write \(e=p^\alpha d\), \(p\nmid d\). For odd \(p\), on each nonzero residue class mod \(p\), the power map pushes Haar to a single coset mod \(p^{\alpha+1}\); any two of the resulting cosets with the same residue mod \(p\) coincide. To see the coset label, use the unique \((p-1)\)-st root of unity in each nonzero residue class, obtained by ordinary simple-root lifting, and separate from \(1+p\mathbf Z_p\). A prime-to-\(p\) power acts bijectively on \(1+p\mathbf Z_p\); raising to \(p\) sends \(1+p^k\mathbf Z_p\) bijectively to \(1+p^{k+1}\mathbf Z_p\), as witnessed by the leading binomial digit at every level. For \(1\le j\le\alpha+1\) the scalar integral is the average over the \(p\) input residues (one term \(1\) from the zero residue, since \(e\ge\alpha+1\)). At \(j=1\) it vanishes iff each output residue occurs once: the only rational relation on the \(p\) distinct \(p\)-th roots has constant coefficients. At \(2\le j\le\alpha+1\) it cannot vanish: the exponent support has at most one element in each fibre mod \(p\), whereas divisibility by \(1+T^{p^{j-1}}+\dots+T^{(p-1)p^{j-1}}\) would force equal coefficients across whole exponent fibres mod \(p^{j-1}\). Beyond that base window the unit contribution is zero and the nonunit part gives \(p^{-1}\) times the same integral at conductor \(j-e\). The inequality \(\alpha+1\le e\) puts the base zero at the beginning of its repeating phase.

At \(2\), for odd \(e\) the odd-input output is uniform on the odds and the base window is \(j=1\). For even \(e=2^\alpha d\), units push to Haar on \(1+2^{\alpha+2}\mathbf Z_2\): split into the two signs times \(1+4\mathbf Z_2\) and apply the same digit argument, starting at \(k=2\) for dyadic squaring. For even \(e\ge4\) the base window ends at \(\alpha+2\le e\), and its coefficients are \((1+\exp(2\pi i u/2^j))/2\) for odd numerator \(u\), zero exactly at \(j=1\). But for \(e=2\), the base reaches \(j=3>e\); at \(j=3\) the nonunit half has integral \(I_1=0\), leaving \(I_3=\exp(2\pi i u/8)/2\), nonzero. This replaces the would-be first repeated zero. For \(j\ge4\), \(I_j=I_{j-2}/2\). In particular \(|I_j|^2=2^{1-j}\) for every \(j\ge2\).

In every case, each sufficiently high scalar band that is not zero has magnitude uniformly comparable to \(p^{-m/e_i}\), by the recursion and the finite nonzero base values. Multiplication over rails proves the zero table and makes the squared magnitude comparable to \(p^{-2mS}\) on unblocked bands. Counting the \(p^m-p^{m-1}\) frequencies yields the sharp Sobolev range.

## One common scaling after the separate clocks

Call an input primitive at block size \(D\) when at least one coordinate is not divisible by \(p^{D/e_i}\). The corresponding part of the law has a nonnegative density \(g\) from a finite residue table: select the first such coordinate, keep its valuation (a finite set) and unit coset, and use the power-map uniformity established above. The complementary block rescales the law by output multiplication by \(p^D\), with probability \(p^{-DS}\). Thus for \(t\ne0\)
\[
 f(t)=\sum_{j=0}^{\lfloor v_p(t)/D\rfloor}p^{D(1-S)j}g(t/p^{Dj}).
\]
The omitted iterates have mass tending to zero. Exactly as in the single-degree case this yields the sharp \(L^q\) endpoint \(q=1/(1-S)\) when \(S<1\) (endpoint excluded): use the upper bound on each valuation shell and a fixed positive-measure primitive ball with all its disjoint dilates for the lower bound. When \(S=1\), the density is \(g(0)v_p(t)/D+O(1)\); bounded if \(g(0)=0\), logarithmically unbounded otherwise. Here \(g(0)>0\) exactly when a primitive zero exists: keeping the valuation of the chosen primitive coordinate, an exact zero gives an open ball of admissible primitive fibre data for the other coordinates, and conversely the uniform-coset formula lifts. When \(S>1\) the density is globally Hölder of exponent \(S-1\); if infinitely many bands are unblocked it cannot be constant in any neighborhood of zero (otherwise the finite table plus renewal outside that neighborhood would make it globally finite-level). Comparing \(p^{Dk}t\) with zero then gives exact exponent \(S-1\) by scaling the difference by \(p^{-D(S-1)k}\).

## An exact dyadic energy and the binary spike

For \(n\ge2\) square rails at \(2\), the squared Fourier energy strictly after depth \(M\ge1+\max v_i\) is exactly
\[
\sum_{m>M}\sum_{u\ \mathrm{odd}\bmod 2^m}|\widehat\mu(m,u)|^2
=\frac{2^{\sum_i v_i-(n-1)M}}{1-2^{-(n-1)}}.
\]
Signs and unit classes can change the density, but not this tail. They decide the spike for \(n=2\): normalize the first coefficient to an odd unit \(a\) and write the second \(b=2^d b_0\) with \(b_0\) odd. A primitive zero exists iff \(d=2k\) is even and \(-b_0/a\equiv1\bmod8\). Its logarithmic slope is exactly \(2^k\) against \(v_2(t)\). Indeed, at modulus \(2^m\) with \(m\ge2k+3\), the primitive zero fibre has \(y\) odd and \(x=2^k z\), and after dividing by \(2^{2k}\) there are four unit \(z\) residues solving the square congruence mod \(2^{m-2k}\). The probability multiplied by \(2^m\) is \(g(0)=2^{k+1}\). So, for example, \(x^2+y^2\) and \(x^2-y^2\) have identical high-frequency energies, but only the latter has a logarithmic spike. The distinction is real arithmetic cancellation invisible to the squared energy.
