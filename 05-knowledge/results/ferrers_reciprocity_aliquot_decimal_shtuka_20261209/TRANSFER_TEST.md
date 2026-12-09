# A precise transfer test: resultant and Artin signs, not a transfer of conjectures

The three-state code admits a common algebraic reading over integers and over function fields. There are two layers: an exact sign calculation, and the separate arithmetic theorem that supplies objects with these signs. Neither is a general absolute-shtuka comparison.

## Resultants reproduce the switch in both settings

For an odd prime p let \(C_p(X)\) be the monic polynomial with roots \(2\cos(2\pi j/p)\), \(1\le j\le h(p)\). It is integral (these are the conjugates of the algebraic integer \(\zeta_p+\zeta_p^{-1}\)). At a q-root, for q≠p,
\[
 C_p(\zeta_q^i+\zeta_q^{-i})
 =\zeta_q^{-ih(p)}\frac{\zeta_q^{ip}-1}{\zeta_q^i-1}
 =\frac{\sin(\pi ip/q)}{\sin(\pi i/q)}.
\]
The first ratio is a cyclotomic unit: both elements \(1-\zeta_q^{ip}\) and \(1-\zeta_q^i\) generate the same prime over q (or use the finite geometric sums for both the ratio and its inverse). The product over the q-root representatives is an integer unit. Its sign from the sines is the Ferrers-floor parity of [the main note](README.md). Therefore \(\operatorname{Res}(C_q,C_p)=(p/q)\). This is the classical real-cyclotomic resultant version of reciprocity, used here to make the comparison literal. Multiplying the C-polynomials over each marked, normalized rail gives exactly the rail-pair symbol, and moving a prime into the central reserve removes its factor from each side.

Over \(\mathbb F_Q[t]\) for Q odd, the quadratic symbol of a monic irreducible G modulo F is \(\chi_Q(\operatorname{Res}(F,G))\), by taking the norm of \(G(t\bmod F)\) to \(\mathbb F_Q\). The identical interchange law for resultants gives the sign \((-1)^{((Q-1)/2)\deg F\deg G}\); see [Pollack's resultant treatment](https://pollack.uga.edu/procyclicreciprocityv5.pdf). In Q≡3 mod 4 and odd degrees this is the same tournament gate. The usual prime-polynomial progression theorem with fixed modulus and growing degree gives all finite marked comparisons there by CRT, just as Dirichlet supplies the integer witnesses. This transports the **local sign algebra** directly and uses different supply theorems for the two global fields.

## A marked coefficient object and its hidden growth

For earlier primes \(p_i\equiv3\bmod4\), use the single multiquadratic Artin object
\[
 L=\mathbb Q(\sqrt{-p_1},\ldots,\sqrt{-p_n})
\]
with the coordinate quadratic character lines marked. At a new prime p not dividing \(2\prod p_i\), arithmetic Frobenius on line i gives \(({-p_i}/p)=(p/p_i)\). This is precisely the retained row in the [joint prime extension](DECIMAL_ALIQUOT_PRIMES.md): all signs come from one finite étale torsor off its ramification, not from separately unrelated local modules. It is an explicit input to the [repository's finite Artin test sector](../gestalten_absolute_artin_shtuka_first_sector_20261208.md), where such returns are already defined. Keeping the marks matters: the trace of a direct sum without the split lines retains only the number of plus signs.

Even a central reserve insertion, which is neutral for the selected cut, changes the underlying coefficient geometry if its new prime is retained. Independent squareclasses give group \(C_2^n\). At each \(p_i\), just one quadratic factor ramifies, with tame inertia two, and 2 is unramified (each \(-p_i\) is a fundamental odd discriminant). Consequently
\[
 |\operatorname{disc}L|=\prod_i p_i^{2^{n-1}}.
\]
On adding a fresh central marked prime p the discriminant becomes \(|\operatorname{disc}L|^2p^{2^n}\). Quadratic reciprocity is self-similar as a **selected observable**, not an assertion that all coefficient complexity, ramification or height is unchanged by a neutral insertion.

## Scope of the function-field comparison

[Scholze's Spec(Z) lecture series](https://www.mpim-bonn.mpg.de/node/23573/) and his [Gestalten notes](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) motivate looking for common objects and compatible transports. [V. Lafforgue's function-field result](https://arxiv.org/abs/1803.03791) really uses shtuka geometry and cohomology for Langlands. [Sawin–Shusterman's result](https://annals.math.princeton.edu/2022/196-2/p01) proves a function-field Chowla/twin-prime result subject to field hypotheses. These are not evidence that every item in a list has already been proved over every function field, or that an available absolute base supplies the integer analogues. Here the chosen finite sign and exact compatibility survive; a global cohomological trace, its purity/positivity and conductor/height control would each need their own theorem. The explicit failure of one integral limit in the decimal–aliquot example gives a small, checkable test for any proposal that would infer a simultaneous integral object just from all finite depths.
