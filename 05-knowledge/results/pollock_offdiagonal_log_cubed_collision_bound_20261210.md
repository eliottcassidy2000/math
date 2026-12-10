# Save one logarithm in the off-diagonal critical Pollock collisions

The [critically balanced five-term energy argument](https://github.com/eliottcassidy2000/math/commit/fe22be5322b7a7f512508027f8a5b06f37531303) bounded its nonzero quadratic-difference contribution by \(O(R^6(\log R)^4)\), summed over centers \(M\asymp R^2\) and offsets of size \(R\). The correct grouping of rational phases saves one logarithm:
\[
             E_{\rm off}\ll R^6(\log(2R))^3.
\]
The bound is unconditional for this contribution. It does not replace the remaining \(R^\epsilon\) loss on the **homogeneous** contribution; see the [exact difference-lattice reduction](https://github.com/eliottcassidy2000/math/commit/8d490e74bed076825d4c5d91afcb0c2bc93092fd). Thus no new log-sharp count of all represented Pollock targets is claimed. If the homogeneous fiber were \(O(R^4)\) per center, the combined method would give \(\gg X/(\log X)^3\) critically balanced distinct targets.

## 1. Put the exact shell and the rational denominator in the same sum

For a colliding pair with each first sum zero, write \(h=\Delta Q\ne0\). Then \(\Delta C=-3Mh\), giving \(|h|\ll R\), \(h\mid\Delta C\), and at most one possible center \(M\) per pair. By swapping, count only \(h>0\). Translating both tuples by a common \(v\in[1,R]\) gives \(R\) distinct enlarged-box encodings, with the differing quadratic moment unchanged and the congruence on cubic difference preserved (the cubic shift is \(3vh\)). Thus \(E_{\rm off}\) is bounded by \(O(1/R)\) times a count in a common interval \(I\) of length \(O(R)\) with equal first sums, positive \(h\ll R\) and \(h\mid\Delta C\). The enlarged count need not have zero individual first sums.

Let
\[
 f(\alpha,\beta,\gamma)=\sum_{x\in I\cap\mathbb Z} e(\alpha x+\beta x^2+\gamma x^3),\qquad
 e(t)=e^{2\pi i t}.
\]
Cover \(h\) by dyadic intervals \([H,2H]\), and take a nonnegative smooth \(W(h/H)\) at least one there, supported on \([1/2,4]\). Expand \(1_{h\mid\Delta C}\) by averaging phases \(e(j\Delta C/h)\); **reduce** each fraction to \(a/q\) and group before taking absolute values. Orthogonality in \(\alpha,\beta\) shows the enlarged weighted count equals
\[
 \sum_{q\le 4H}\ \sum_{(a,q)=1}\ \int_{[0,1]^2}
    |f(\alpha,\beta,a/q)|^{10} K_{H,q}(\beta)\,d\alpha\,d\beta ,
 \qquad
 K_{H,q}(\beta)=\sum_{k\ge1}\frac{W(kq/H)}{kq}e(-kq\beta).
\]
The denominator 1 includes the zero fraction. This identity does not assume nonnegative summands after reduction; the original physical count is nonnegative.

Put \(L=H/q\) and \(\psi(u)=W(u)/u\), smoothly extended by zero. Poisson summation applied to \(H^{-1}\sum_{k\in\mathbb Z}\psi(k/L)e(-kq\beta)\) gives the pointwise majorant
\[
 |K_{H,q}(\beta)|\ll \frac1q\sum_{\ell\in\mathbb Z}(1+L^2(q\beta-\ell)^2)^{-1}.
\]
The right-hand side is positive and its Fourier coefficients at frequencies \(kq\) are a constant times \(H^{-1}e^{-2\pi |k|q/H}\), all nonnegative; the other coefficients vanish. This follows from the elementary Fourier transform of \((1+x^2)^{-1}\).

## 2. A nonzero quadratic slice has no generic harmonic loss

Define \(U_v\) to count two triples in \(I\) with equal first sum and difference of square sums \(v\). One has
\[
 U_0\ll R^3\log(2R),\qquad
 U_v\ll R^3\sigma_{-1}(|v|)\quad(v\ne0),\qquad
 \sigma_{-1}(n)=\sum_{g\mid n}g^{-1}.
\]
Indeed the nonzero difference vector of the triples is \(g z\), \(z\) primitive, \(\sum z_i=0\), \(\|z\|_\infty\ll R/g\). The square equation forces \(g\mid v\) and leaves a linear equation with normal \(z\) on one of the triples. If a coordinate has largest absolute value \(B\), solve for that coordinate; the remaining two satisfy one surjective linear congruence modulo \(B\). Each \(B\)-square contains \(B\) possibilities, so the box contributes \(O(R^2/B)\) since \(B\ll R\). There are \(O(B)\) primitive differences in each shell, giving \(O(R^3/g)\) per \(g\). At \(v=0\) sum over all \(g\ll R\) and add the equal-triple term.

The \((0,kq)\) Fourier coefficient of \(|f(\alpha,\beta,a/q)|^6\) is bounded absolutely by \(U_{kq}\); the cubic phase does not change this count bound. Therefore, integrating the preceding positive majorant times \(|f|^6\) gives
\[
 \int_{[0,1]^2}|f|^6|K_{H,q}|\ll
 R^3\left(\frac{\log(2R)}H+\frac{\sigma_{-1}(q)}q\right).
\]
Use \(\sigma_{-1}(kq)\le\sigma_{-1}(k)\sigma_{-1}(q)\) and
\(\sum_{k\ge1}e^{-ck/L}\sigma_{-1}(k)\ll L\), the latter by expanding divisors and using \((e^x-1)^{-1}\le1/x\). This is the saving: only the zero quadratic slice pays the full logarithm; the nonzero slices are first combined with a genuine positive Fourier majorant.

## 3. Remaining four factors and summation

For reduced rational cubic phase \(a/q\) with \(q\ll R\), the standard twice-differenced bound (also used in the previous note) gives
\[
 \|f(\cdot,\cdot,a/q)\|_\infty^4
 \ll R^4\frac{\tau(q)}q+R^3\log(2R).
\]
In detail, differencing gives \(R\sum_{|r|,|s|\ll R}\min(R,\|6ars/q\|^{-1})\). For fixed \(r\), group \(s\) by residue modulo \(q/\gcd(6r,q)\), to get a zero-residue term and \(O(R\log(2R))\). Summing the zeros uses \(\sum_{|r|\ll R}\gcd(6r,q)\ll R\tau(q)\).

Write \(\ell=\log(2R)\). Combining the supremum for four factors, the six-factor bound above, the \(O(q)\) possible numerators and the \(O(1/R)\) translation factor gives at each \(H\)
\[
 E_{\rm off}(H)\ll
 R^6\left((\log(2H))^2+\ell\log(2H)\right)+R^5 H\ell^2.
\]
Here \(\sum_{q\le 4H}\tau(q)\ll H\log(2H)\),
\(\sum_{q\le4H}\tau(q)\sigma_{-1}(q)/q\ll(\log(2H))^2\), and
\(\sum_{q\le4H}\sigma_{-1}(q)\ll H\), by expanding the divisor sums. Summing the powers of two up to \(O(R)\) proves the stated \(R^6\ell^3\) bound. This still discards the real size condition on \(\Delta C/h\) after identifying the center; that condition may permit a further saving.

## Archive transfers

- [March S40 hereditary phase audit](https://github.com/eliottcassidy2000/math/commit/55925e55853d65c401b22a79e825d80bde76f45e): a distinguished phase need not propagate to neighboring slices. Here the zero quadratic slice has different arithmetic from the nonzero slices and must be kept separate.
- [July S213 Fourier completion](https://github.com/eliottcassidy2000/math/commit/f4adbd9858cacaaa08f3bc10a48c48421df1a7d4d): use exact orthogonality before upper bounds. Here grouping reduced denominators retains the relation \(q\mid h\) inside a positive comparison kernel.
- [October first actual owner collision](https://github.com/eliottcassidy2000/math/commit/3379f905b3c3b6e3e9ceabe30bde6554407d3739): keep the precise collision owner rather than treating distinct labels as interchangeable. Here the grouped \(h\)-shell owns the log loss; bounding each original Fourier numerator alone would erase the saving.

The contemporaneous filter discussion also distinguished a continuous phase region from the permitted sampling lattice. The useful arithmetic analogue here is the Poisson majorant on the actual denominator sublattice, not any transfer of a GRH filter result.


## 4. Retaining the archimedean shell saves a second logarithm

**Sharper unconditional off-diagonal result:** \(E_{\rm off}\ll R^6(\log(2R))^2\). This supersedes the bound at the start of this note, without changing the homogeneous limitation. If the homogeneous fiber were \(O(R^4)\) per center, the corresponding conditional distinct-target bound would now be \(\gg X/(\log X)^2\).

In each dyadic shell keep \(|\Delta C|\ll R^2 H\), which holds in the original collision and remains true after the common translation. Introduce a nonnegative band-limited majorant \(B(\Delta C/(R^2 H))\) of 1 on that fixed interval: take a suitably scaled squared sinc, whose Fourier transform is a nonnegative triangle supported on \([-\delta,\delta]\). Choose the fixed \(\delta>0\) sufficiently small. The identity of section 1 now has one extra integral against \(\widehat B(\xi)\); its cubic phase is \(a/q+\xi/(R^2H)\), and the same \(K_{H,q}\) is retained. The six-factor bound of section 2 is uniform in this perturbed cubic phase, since it was derived by bounding the absolute Fourier coefficients by the unweighted quadratic counts.

We use the following averaged replacement for the rational fourth-power bound:
\[
 \int_{-\delta}^{\delta}|\widehat B(\xi)|
 \|f(\cdot,\cdot,a/q+\xi/(R^2H))\|_\infty^4\,d\xi
 \ \ll\ R^4 (H/R)^{1/2}\frac{\tau(q)}q+R^3\log(2R).
\]
Indeed double differencing gives the same sums with phase
\[
       6ars/q+6\xi rs/(R^2H).
\]
For \(q\le4H\), small fixed \(\delta\) makes the perturbation smaller than half the distance of any nonzero rational residue from the nearest integer (uniformly for \(|r|,|s|\ll R\)). Thus the nonzero residues contribute \(O(R^3\log(2R))\) as before, and the \(rs=0\) rows contribute \(O(R^3)\). On the remaining zero residues \(q\mid 6rs\), with \(rs\ne0\), the new geometric sum is bounded by
\[
 \min\!\left(R,\frac{C R^2 H}{|\xi rs|}\right)
 \ \le\ C R^{1/2}\left(\frac{R^2H}{|\xi rs|}\right)^{1/2}.
\]
The \(|\xi|^{-1/2}\) integral is finite. Further,
\[
 \sum_{\substack{0<|r|,|s|\ll R\\q\mid6rs}}|rs|^{-1/2}
       \ll R\,\tau(q)/q.
\]
For each \(r\), sum over multiples of \(q/\gcd(6r,q)\) for \(s\), giving \(O(\sqrt R\,\gcd(6r,q)/q)\). Then expand \(\gcd(r,q)=\sum_{d\mid(r,q)}\varphi(d)\), use \(\gcd(6r,q)\le6\gcd(r,q)\), and sum over the multiples of \(d\) for \(r\), which gives \(O(\sqrt R\,\tau(q))\). Putting the factors together proves the averaged fourth-power bound.

Consequently the first term of the dyadic estimate in section 3 acquires a factor \((H/R)^{1/2}\), whereas the \(R^5H\ell^2\) term is unchanged. Both now sum geometrically (the logarithms are always \(O(\ell)\)), proving the unconditional \(R^6\ell^2\) estimate. The saving comes from keeping the true scale of the cubic difference while summing coherently over reduced rational phases, not from assuming those phases are uniformly distributed.
