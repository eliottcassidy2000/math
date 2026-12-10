# Resonant poles give a geometric law for random marked Heisenberg breaks

2026-12-10. The [polewise marked break formula](https://github.com/eliottcassidy2000/math/commit/1ecb016699d94fa030bafe5cd307814c77818113) optimizes the central twist for a specified Laurent pair. The [twist spectrum](https://github.com/eliottcassidy2000/math/commit/ef53e447ccc918d820591d72b397a84186fc669d) counts twists once the two monomial marks are fixed. Here the **second horizontal mark varies**. Its exact counting function separates resonant and nonresonant poles. In a long address almost every minimizing break is integer, with a geometric deficit from the last allowed resonant pole, although many individual marked pairs have fractional minimum. This is for formal equal-characteristic local fields, not an analytic Habiro statement.

## Exact finite census with a split tame character

Fix odd \(p\), \(q=p^f\), \(K=\mathbb F_q((t))\), and a first mark \(a=\lambda t^{-m}\), \(m>0\) prime to \(p\) and \(\lambda\ne0\). Let \(e\mid p-1\) (the untwisted case is \(e=1\)); restrict the second mark to reduced poles \(1\le n\le N\), \(p\nmid n\), \(n\equiv r\pmod e\). Its constant Artin–Schreier class is arbitrary if \(r\equiv0\pmod e\), and zero otherwise. These are exactly the classes of the chosen split tame weight under \(t\mapsto\zeta t\), with eigenvalue \(\zeta^{-r}\). Work in upstairs break units; the corresponding mixed break downstairs is divided by \(e\).

For \(B\ge m\), count \(U_B\) among the **off-diagonal** allowed poles \(n\ne m\) by the following rules:
\[
 \begin{array}{ll}
 n\equiv-m\pmod p: & m+n\le B,\\
 n\not\equiv-m\pmod p: & \max(m,n)+\min(m,n)/p\le B.
 \end{array}
\]
Let \(I\) indicate that \(m\le N\) and \(m\equiv r\pmod e\). Set \(d_B=f\) if \(B\ge m+m/p\), and \(d_B=1\) otherwise. The exact number of independent second marks with optimal highest break at most \(B\) is
\[
 \boxed{\quad p^{\,\mathbf1_{r=0\bmod e}+fU_B+I d_B}-p^I.\quad}
\]
For \(B<m\) this count is zero. The proof is a product: at an off-diagonal pole the entire coefficient field is allowed or just zero, by the maximum formula. At the diagonal the permitted coefficients are \(\lambda\mathbb F_p\) until the threshold \(m+m/p\), when the full field opens. Constants contribute one \(\mathbb F_p\)-dimension when allowed. Dependent second marks are exactly the \(p^I\) points on the first-mark line admitted by the address (including zero), and all meet the coefficient tests. This also covers a constant independent second mark, when present.

One can count jointly with centered central twists of prescribed break support. For the full central-character budget \(B\) in the mixed problem, the number of character labels per admissible independent mark is
\[
 p^{\,\mathbf1_{m+r=0\bmod e}+
     f\,\#\{\,1\le l\le B:p\nmid l,\ l\equiv m+r\bmod e\,\}}.
\]
Indeed the canonical minimizing twist has the product eigenweight, and the remaining allowed twists form its translate by the displayed filtered character space. As in the fixed-mark calculation, a higher character cannot cancel a fractional or \(p\)-divisible top break, and if the minimum is \(m\) any twist of break above \(m\) still raises it. This counts labels of lifts, not necessarily distinct mixed extension kernels; see the [compatible-shear quotient for fixed monomial marks](https://github.com/eliottcassidy2000/math/commit/cad65809181ee90e327f7a0b7b7394aa6d9330b7). For \(e=1\), one may divide the latter multiplicity by \(p^2\) to count extension kernels for each fixed independent pair. Two surjective lifts have the same kernel exactly when they differ by an automorphism of the Heisenberg group inducing the identity on its horizontal quotient. These automorphisms fix the center (the commutator) and multiply the two horizontal generators independently by central scalars, so their action adds the \(p^2\) distinct characters in the horizontal span. Both horizontal breaks are already within budget.

## Geometric endpoint law

Let \(p,q,e\) be fixed and let \(m,N\to\infty\) with \(N/m\to\rho\in(0,\infty)\). Choose the second mark uniformly among the independent marked addresses with no break filter. Let \(n_0\) be the largest \(n\le N\) satisfying \(n\equiv r\pmod e\) and \(n\equiv-m\pmod p\). The latter class never contains a multiple of \(p\). The allowed resonant poles therefore occur in steps of \(ep\). With exception probability \(\exp(-\Omega(m))\), the optimal break \(B_*\) is an integer \(m+n_0-epG\). The law on this event has total variation error \(\exp(-\Omega(m))\) from the distribution with
\[
 \Pr(G=j)=(1-q^{-1})q^{-j},\qquad j=0,1,2,\ldots .
\]
More precisely the law of \(B_*\), including its possible noninteger values, is within that error of the unrestricted geometric law mapped by \(j\mapsto m+n_0-epj\). To see this, the largest possible nonresonant height is at most \(\max(m,N)+\min(m,N)/p\), whereas the greatest resonant height is \(m+n_0=m+N-O(ep)\). The gap is \((1-1/p)\min(m,N)-O(ep)=\Omega(m)\). Within a fixed small multiple of \(m\) of the leading resonant pole, the last occupied resonant site therefore gives the answer regardless of every other coefficient. Before excluding dependent marks these coefficients are independent uniform field elements, so the initial run of zeros has exactly the corresponding geometric prefix probabilities. The chance of running through that whole high band, or of drawing a dependent mark, is exponentially small. Downstairs the same deficit spacing is \(p\).

## A macroscopic lower-tail rate

For a fixed real \(b>1\), put
\[
 x_{\rm nr}(b)=
 \begin{cases}
 p(b-1),&1<b\le1+1/p,\\
 b-1/p,&b\ge1+1/p .
 \end{cases}
\]
Then for the same law of the second mark,
\[
 -\lim_{m\to\infty}\frac1m\log_q\Pr(B_*\le bm)
 =
 \frac{(\rho-(b-1))_+}{ep}
 +\frac{p-2}{ep}\,(\rho-x_{\rm nr}(b))_+ .
\]
Indeed the cap in normalized pole position is \(b-1\) on the resonant class and \(x_{\rm nr}(b)\) on the \(p-2\) nonresonant classes that are prime to \(p\). Each combined residue class has density \(1/(ep)\); the diagonal, constants and endpoints affect only \(O(1)\) dimensions. For \(b>1\) there are \(\Omega(m)\) allowed coefficient positions, so excluding the first-mark span does not change the logarithmic rate. The change of slope from losing the ordinary poles is distinct from the loss of the resonant ones. This is a finite-address counting law; it does not bound deeper Witt length.

For a finite check take \(p=q=5,e=1,m=7,N=4\). The minimum candidates are \(7,7+1/5,7+2/5,7+4/5,10\); the four nonconstant coordinates enter in order \(1,2,4,3\), not their original Laurent order. Direct enumeration of the constant and four reduced coefficients gives cumulative independent counts \(4,24,124,624,3124\). For instance selecting the lower pole 3 forces 10 even in the presence of a nonzero pole 4.

~~~js
const hist=Array(5).fill(0),heights=[35,36,37,50,39]; // breaks scaled by 5
for(let word=1;word<5**5;word++){
 let B=35;
 for(let j=0;j<5;j++)if(Math.floor(word/5**j)%5)B=Math.max(B,heights[j]);
 [35,36,37,39,50].forEach((cap,i)=>{if(B<=cap)hist[i]++;});
}
if(hist.join()!=="4,24,124,624,3124")throw Error(hist);
~~~
