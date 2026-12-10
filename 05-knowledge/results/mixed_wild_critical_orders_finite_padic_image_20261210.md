# Mixed wild critical orders have a finite exact image reader

December 10, 2026. [Euler's first-carry rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796888816000059) handles mixed critical orders when they are prime to the residue characteristic. When an order is divisible by \(p\), a slot starting one valuation later can change the next digit without sharing the leading valuation. The exact replacement keeps a bounded-width window. It yields a finite membership algorithm and rational Haar measure for any fixed collection of mixed tame or wild germs over an odd prime.

## Normal form and window

For a single analytic critical germ \(f(t)=c+t^e a(t)\), assume \(a\) has integral coefficients and \(a(0)\) is a unit. Let \(b=v_p(e)\). On the disc \(t=p^h z\) with \(h\ge b+1\), the unit series \(a(p^h z)/a(0)\) has an analytic \(e\)-th root in \(1+p\mathbb Z_p\langle z\rangle\): use \(\exp(e^{-1}\log(\cdot))\). Multiplication by this root is an analytic reparameterization of \(z\) congruent to the identity mod \(p\), and is bijective by Hensel lifting. Thus on this smaller disc the centered image is exactly \(p^{eh}a(0)\mathbb Z_p^{\,e}\), where the superscript denotes powers. This does not assert that a shallower wild disc already has that normal form.

It suffices, therefore, to study
\[
S=\left\{\sum_i p^{c_i}\lambda_i x_i^{e_i}:x_i\in\mathbb Z_p\right\},
\qquad \lambda_i\in\mathbb Z_p^\times,\ c_i\ge0,\ e_i\ge1.
\]
Write \(B=1+\max_i v_p(e_i)\), \(L=\operatorname{lcm}_i(e_i)\), and \(C=\max_i c_i\). On the units, the image of \(x\mapsto\lambda_i x^{e_i}\) is a finite union of cosets mod \(p^{b_i+1}\), \(b_i=v_p(e_i)\). Indeed Teichmüller units give the finite residue choices and the principal unit image is \(1+p^{b_i+1}\mathbb Z_p\) by the logarithm. This is the usual [local Waring unit mechanism](https://www.math.canterbury.ac.nz/~f.voloch/Pdfs/waring3.pdf); the window below keeps unequal orders and different shifts together.

For a tuple with some nonzero slot let \(v\) be the least slot valuation. For each slot keep its offset \(d_i\) from \(v\) if \(d_i<B\), and otherwise disregard it (it can be set to zero). At least one offset is zero. An offset is allowed exactly when \(v+d_i\ge c_i\) and \(v+d_i\equiv c_i\pmod{e_i}\). For each allowed choice and each allowed unit residue, sum the normalized terms modulo \(p^j\), where
\[
j=\min_{\text{kept }i}(d_i+b_i+1)\le B.
\]
The ball of radius \(p^{-j}\) around that sum is **all** attained: a slot realizing the minimum precision supplies its entire coset while the others are fixed. Conversely a discarded slot has no effect mod \(p^j\). Take the union of these balls as \(V_v\), stored as residues mod \(p^B\). Then the exact image is
\[
S=\{0\}\cup\bigcup_{v\ge0} p^v V_v .
\]
The table \(V_v\) is periodic modulo \(L\) once \(v\ge C\). In the tame case \(B=1\), this gives precisely the first-carry rule.

## Finite membership and exact measure

Construct \(V_v\) for \(0\le v<C+L\). If some \(V_v\) contains the zero residue mod \(p^B\), then \(p^{v+B}\mathbb Z_p\) is full. The first such \(v\) is in the finite table, so the remaining membership tests are at lower valuations. Otherwise every normalized output has valuation less than \(B\). For a target of valuation \(h\), test only starts \(v\in[h-B+1,h]\) with \(v\ge0\). The decision from these starts depends only on the unit target digits modulo \(p^B\), and is periodic in \(h\bmod L\) for \(h\ge C+B-1\). This proves a finite exact algorithm in both cases. Counting accepted unit residues per valuation and summing their masses \(p^{-h}/p^B\) gives a finite sum plus either a full ball or a periodic geometric series. Hence the measure is rational.

## A wild example at 3

For \(S=3^2\mathbb Z_3^{\,2}+3^3\mathbb Z_3^{\,3}\), valuations 2 and 4 have only the normalized unit digit \(1\bmod3\). At valuation 3, cube units give \(\pm1\bmod9\); a square one step later adds either \(0\) or \(3\bmod9\), giving exactly \(1,2,4,8\bmod9\). There is no way to reach valuation 5. At valuation 6 the two leading valuations coincide: a squared unit gives \(1\bmod3\), while the cube provides either sign. The tame square then supplies the full appropriate mod-3 coset, giving all of \(3^6\mathbb Z_3\). Lower starts cannot carry into those gaps because their normalized leading digits are nonzero.

Thus the exact mass is \(1/27+4/243+1/243+1/729=43/729\). A first-digit comparison alone would miss the additional unit digits at valuation 3; cleaning the coordinate by a wild analytic root does not remove the need to keep that second digit.
