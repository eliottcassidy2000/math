# A marked endpoint breaks the modular singleton illusion at exactly \(p\) runs

December 11, 2026. [Euler's finite-difference replacement rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796953481075029) makes an unmarked transitive block of size \(p\) indistinguishable from one vertex mod \(p\). With an honest start or end at its extremal vertex the illusion still holds through \(p-1\) occupied runs, but **fails first at \(p\)**. Other positions are detectable with one run. More generally the marked profiles also have explicit port polynomials, over any modulus.

## One prescribed slot

Number the ordered block \(1,\ldots,m\). For a marked vertex \(a\) prescribed to start one specified path slot, allow all other slots to be empty for the moment. With \(z\) total slots, the count is
\[
                         f_a(z)=(z-1)^{a-1}z^{m-a}.
\]
Each old vertex before \(a\) must avoid the specified slot; every later vertex has all \(z\) choices; each assigned set gives its unique increasing path. Requiring all \(r-1\) unspecified slots to be nonempty gives \(\Delta^{r-1}f_a(1)\). The end version is obtained by reversing the linear order.

Take \(m=p\), prime. A marked start at \(a>1\) has zero one-run count, rather than the singleton's one. For \(a=1\), \(f_1(z)=z^{p-1}\) is 1 at every nonzero residue and 0 at zero. Thus for \(1<r<p\) all terms in \(\Delta^{r-1}f_1(1)\) are the finite difference of a constant, giving zero. At \(r=p\) exactly its final term changes and the value is \(-1\bmod p\); it counts \((p-1)!\) actual assignments, consistent with Wilson. For \(r>p\) there is no onto assignment. The same first discrepancy holds for the marked end \(a=p\). Thus a reduction that only ever reaches \(p-1\) runs can also transport the extremal mark without seeing the inflated size, even though the full marked tower cannot.

## Two separate marked slots

Prescribe a start \(a\) in one slot and an end \(b\) in a different slot, \(a\ne b\). The independent-choice polynomial is
\[
 f_{a,b}(z)=
 \begin{cases}
 (z-1)^{a-1+m-b}\, z^{\,b-a-1},&a<b,\\
 (z-1)^{b-1+m-a}\,(z-2)^{a-b-1},&a>b .
 \end{cases}
\]
Every vertex smaller than \(a\) avoids the start slot; every vertex larger than \(b\) avoids the end slot. If \(a>b\), the intermediate vertices avoid both. This gives the displayed counts directly. The exact ordered all-nonempty profile is \(\Delta^{r-2} f_{a,b}(2)\), by inclusion–exclusion over just the unmarked slots. Fixing quotient run words makes these local formulas valid with arbitrary exterior endpoint conditions.

For comparison, already for arbitrary tournaments rather than transitive ones, a different modular rule gives a universal *zero* filler: every ordered cover by ordered paths has trivial stabilizer in the automorphism group, because fixing the cover fixes every vertex in its path position. Consequently the order of the automorphism group divides every unmarked count, and the order of a pointwise stabilizer of the marked labels divides the corresponding marked counts. If \(p\) divides the relevant order, every such count is zero mod \(p\), not the singleton profile. This places the modular size replacement and the modular cancellation block in the same ordered-cover formalism without conflating them.