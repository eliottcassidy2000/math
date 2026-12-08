# Primitive cube test for tournament GRH

Follow-up to the [marked triangle deficit](tournament_deficit_grh_crt_interaction_20261208.md) and [score-to-circulation cancellation](tournament_cancellation_pythagorean_edit_345_20261208.md). This sharpens what must be bounded, gives a legal relation-only test and an unconditional regime, and does not claim GRH.

## 1. Filter the conductor by actual two-way moves

Keep the earlier signed degree stream \(d_a(x)=\lfloor R_a(2x)\rfloor-\lfloor2R_a(x)\rfloor\), \(a\in G=(\mathbb Z/q)^\times\). Write \(D_a(x)\) for its unrounded value. For each \(p\mid q\), let \(K_p=\ker(G\to(\mathbb Z/(q/p))^\times)\). The kernel is cyclic: it is the unit group modulo p if the exponent is one, and has order p if the exponent is at least two. In particular if \(2\parallel q\), one kernel is trivial and there are no primitive characters of conductor q. For \(q=1\) use the empty product.

Let \(M_p\) average over \(K_p\). These are commuting orthogonal projections in the Euclidean residue space. The product \(P_q=\prod_{p\mid q}(I-M_p)\) is exactly the projection onto characters of conductor q. Choose one generator \(h_p\) per kernel and let \(U_p\) shift residue labels by that generator. Put \(B_q=\prod_{p\mid q}(I-U_p)\). On characters it vanishes off the very same primitive space and has nonzero multiplier throughout that space. Consequently \(\|B_qv\|_2\asymp_q\|P_qv\|_2\) whenever that space is nonempty. The lower constant can be taken as \(\prod_p 2\sin(\pi/|K_p|)\), the upper as \(2^{\omega(q)}\).

At each anchor residue a, \(B_qd\) is just one alternating cube of \(2^{\omega(q)}\) signed counts, with opposite corners shifted by each chosen generator. The old graph reads each local count by opposing apices. A single chosen legal relabeling per factor gives the full primitive test; no character values or additional arithmetic weights are needed in the finite board. Every cut preserves locality: dropping the p-slot makes its paired contributions cancel. At 105, generators can be chosen as 2 on mod 3, 2 on mod 5, 3 on mod 7, each acting trivially on the other slots. This is an eight-contact action that hears **all** primitive characters through its translates, unlike one fixed unshifted eight-contact projection.

There is an exact Pythagorean conductor decomposition for the unrounded energy. Orthogonal characters of conductor f dividing q form a component whose squared norm is
\[
 \frac{\phi(f)}{\phi(q)}\,\|P_fD^{(f;q)}(x)\|^2.
\]
Here \(D^{(f;q)}\) is the lower-modulus count still omitting integers not coprime to q, so it is **precisely** the projection-by-summing of the q-board onto f. Replacing \(D^{(f;q)}\) by the normal f-board changes its norm by \(O_q(1+\log x)\) because only powers of finitely many primes are added. Thus the primitive test classifies the exact missing leg for each conductor, including prime-power levels, not only squarefree CRT axes.

## 2. Weaker sufficient inequality: cancel within each band first

Define the single band-averaged cube vector
\[
 V_q(X)=\frac1{\log 2}\int_X^{2X}B_qd(x)\,\frac{dx}{x}.
\]
The **full exponent remains exact**:
\[
 \limsup_{X\to\infty}\frac{\log(1+\|V_q(X)\|_2^2)}{\log X}
   =2\sup_{\chi\ \mathrm{primitive}\bmod q}\sup_\rho\Re\rho ,
\]
for q admitting primitive characters. In particular it is enough to prove \(\|V_q(X)\|^2=O_q(X)\) for each conductor. Neither the pointwise estimate on every board in the interval nor the mean of its squared length is required: first add the signed vectors, *then* square once. The estimate can be tested on integer X or every eighth integer X. It can also be formulated as a weighted sum of integer boards within each band; the derivative bound for \(D\) and bounded rounding give only \(O_q(1)\) difference in the band average. This is not a claim that the very sparse set \(X=2^j\) alone suffices.

Proof: in a primitive character, the Mellin multiplier of the old response is \((2^s-2)/(s(s+1))\). Integrating over the factor-two window multiplies by \((2^s-1)/(s\log2)\), aside from an entire lower-end correction. The new factor has no zeros in the critical strip, so all nontrivial zero poles survive. The primitive cube multiplier is nonzero as well. Bounded rounding contributes a function holomorphic in \(\Re s>0\). As in the earlier deficit proof, the rightmost poles give the lower limsup inequality even if there is no rightmost *attained* real part. The upper bound follows from the absolutely convergent once-integrated explicit formula and bounded window length. See [Harper–Lamzouri for the character explicit formula](https://wrap.warwick.ac.uk/id/eprint/92816/1/WRAP-orderings-weakly-correlated-random-variables-contestants-Harper-2017.pdf#page=8) and the previous note for the integrated form.

## 3. Make the cancellation target a real weighted prime-pair sum

The response vector before rounding is \(\sum_{n\le2x,(n,q)=1}\Lambda(n)W(n/x)e_{[n]}\), where
\[
 W(t)=\begin{cases}-1+3t/2&0\le t\le1,\\1-t/2&1<t\le2,\\0&t>2.\end{cases}
\]
For the sharp orthogonal primitive energy, the exact pair kernel is
\[
 \langle e_a,P_q e_b\rangle
 =\prod_{p^j\parallel q}\left(
  [a_p=b_p]-\frac{[a_p\equiv b_p\bmod p^{j-1}]}{|K_p|}
 \right).
\]
The form is thus real and signed: every pair that fails one shared parent condition vanishes, and surviving pairs are read as agreement minus the within-parent baseline in each local slot. After time averaging, the same formula holds with the time-averaged \(W\) in each weight. This is where the Hodge-style cancellation analogy is precise: compute the cross contributions before taking an absolute value. Bounding the off-diagonal by absolute values does not establish the desired fixed-conductor estimate.

Two unconditional benchmarks:

* For \(Q\ge1\), [the multiplicative large sieve](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=14) and Parseval give
\[
 \sum_{Q<q\le2Q}\|P_qD(x)\|^2
 \ll (x/Q+Q)\,x\log(2x).
\]
Indeed, divide the usual weights \(q/\phi(q)\) by \(q\ge Q\), and \(\sum_{n\le2x}|\Lambda(n)W(n/x)|^2\ll x\log(2x)\). The same estimate holds for band-averaged unrounded vectors by Jensen, and rounded vectors add at most \(O(Q^2)\) to an upper bound up to constants. For \(Q\asymp\sqrt x\), this is average \(O(x\log x)\) per modulus. It is not a fixed-q bound.
* Conversely the logarithm cannot just be removed from a bound uniform in all conductors for the old instantaneous energy. For a prime \(q>2x\) distinct supported integers never share a residue, and \(P_q\) just removes the constant. The diagonal is \((1/3+o(1))x\log x\), since \(\int_0^2W^2=1/3\) and partial summation with the PNT gives \(\sum\Lambda(n)^2 W(n/x)^2\sim x\log x/3\). The subtracted constant energy is \(O(x^2/q)=O(x)\). Rounding costs \(O(\sqrt x)\) in norm, since only at most \(2x\) coordinates have rounding errors. Thus the same asymptotic holds for the rounded primitive energy, uniformly for prime \(q>2x\). More generally for \(q=p^j,\ j\ge2,\ p^{j-1}>2x\), no two integers in support share a parent; the leading coefficient becomes \((1-1/p)/3\). If p is small, omitting its powers affects only polylogarithmic terms. The same diagonal obstruction holds in the band-averaged criterion for prime \(q>4X\), with the positive constant \(\int_0^4 [(\log2)^{-1}\int_1^2 W(t/u)du/u]^2dt\). This is self-energy before off-diagonal cancellation can take place, not evidence of an off-line zero.

## 4. The proper-shadow barrier survives nonnegative arithmetic admission

An earlier eight-cell signed trade was only a finite snapshot. Here is a full legal nested countermodel to the idea of proving the bound from proper shadows and a linear main term alone. Take the alternating ±1 CRT cube \(f\) on q=105, with zero elsewhere, and for any \(1/2<\beta<1\) assign every unit integer n the positive bounded weight \(1+\tfrac12 f([n])n^{\beta-1}\). Use the same Riesz ramps, rounding, and fixed apex comparisons. In a residue class, summation against the progression count \(t/q+O(1)\) gives
\[
 R_a(x)=\frac{x}{2q}+\frac{f(a)x^\beta}{2q\,\beta(\beta+1)}+O_q(1).
\]
For the error, the weight \(t^{\beta-1}(1-t/x)\) has bounded variation on \(1\le t\le x\); the singularity below 1 contributes only a bounded amount to the integral. Every proper shadow of the signed dilation is consequently \(O_q(1)\) at **all** heights, and all vertex admissions are nonnegative and monotone. But the primitive cube has norm \(\asymp_q x^\beta\), even after band averaging, since the filter at \(\beta\) is nonzero. This uses artificial weights, not actual primes; that is precisely what it proves. A successful argument must use a restriction on full-conductor *prime-pair* correlations that this lawful board does not obey.

## Remaining proof obligation

For each fixed q, estimate the real pair sum of §3 with band weights by \(O_q(X)\), or find an arithmetic operation that pairs its signed terms to that precision. This trims away both lower-conductor estimates and pointwise-in-band control. The unconditional large sieve misses the fixed-q regime, while the high-q diagonal identifies a concrete reason a single absolute estimate in all moduli cannot work.
