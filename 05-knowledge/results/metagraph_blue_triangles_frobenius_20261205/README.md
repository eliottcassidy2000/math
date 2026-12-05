# From three metagraph parts to right triangles

This uses the [three-color classification](../metagraph_three_color_common_heights_20261205/README.md), the [three-to-five address interface](../matrix_tiling_trijection_five_states_20261205/README.md), the [ABC Ferrers recursion](../colored_ferrers_recursion_20261203/WORD.md), the [Zeckendorf and fork atlas](../chanpak_fano_ferrers_gain_triangle_20261205/README.md), and the [projective Fermat edge](../platonic_f1_fermat_independent_edits_20261205/README.md).

## 1. A primitive triangle comes from the blue sites and the two black sheets

Do not conflate four different three-way partitions: (a) the \(T/M/S\) component types at order four; (b) what marked carriers are available (path, triangle plus isolate, star); (c) pure blue, pure black, mixed; (d) for a single presentation fiber fixed by reflection, the fixed sites and the two equal sides of the reflection pairs. The last split has *sizes* \(s=b+2r\), where \(s\) is the tiling count and \(b\) its blue count. No canonical choice of the two sides of each pair is needed.

For a mixed class \(s\) and \(b\) are odd. Set \(g=\gcd(b,r)=\gcd(b,s)\). Count the blue sites plus one black sheet, and a single black sheet alone:
\[
 m=(b+r)/g,\qquad n=r/g .
\]
These are relatively prime and of opposite parity, since their sum \(s/g\) is odd. Thus Euclid's construction gives a genuine primitive right triangle. In terms of the reduced blue fraction \(a/d=b/s\),
\[
 (\text{odd leg},\text{even leg},\text{hypotenuse})
       =\left(ad,\frac{d^2-a^2}{2},\frac{d^2+a^2}{2}\right).
\]
The blue fraction is the tangent of half the angle measured from the even leg: the normalized complex coordinate is \((1-\beta^2+2i\beta)/(1+\beta^2)\). Pure blue and pure black give the two degenerate endpoints; mixed gives the open quarter-circle. This is a map on counts, not a bijection of tournaments with triangles. Conversely every primitive right triangle arises from a unique pair of relatively prime positive odd integers \(a<d\); realizing that ratio by a tournament is a further question.

| tournament witness | \((s,b)\) | primitive triangle |
|---|---|---|
| strong four-vertex node | \(5,3\) | \((15,8,17)\) |
| mixed five-core backward mask 10 | \(9,3\) | \((3,4,5)\) |
| one-arc repair of that core, mask 8 | \(9,1\) | \((9,40,41)\) |
| mixed five-core backward mask 40 | \(5,1\) | \((5,12,13)\) |

Masks use the lexicographic pair list. The \(23\to25\) offset repair in the earlier work holds the nine unmarked paths fixed but moves the Euclid angle from the \(3\!-\!4\!-\!5\) triangle to \(9\!-\!40\!-\!41\). Its grounded effect is the blue count \(3\to1\) with two equal black sheets growing in size, not a monotonic statement about all arc flips.

The three [Berggren branches in Euclid parameters](https://www.ejpam.com/ejpam/article/download/5323/1687), \((2m-n,m),(2m+n,m),(m+2n,n)\), act on the blue-fraction coordinate by
\[
     \beta\longmapsto\frac{\beta}{1+2\beta},
     \qquad\frac1{2+\beta},
     \qquad\frac1{2-\beta}.
\]
These are three precise targets for tournament operations, not known lifts of the whole tree. At \(\beta=1/3\) the three children seek \(1/5,3/7,3/5\): the first and third exist as above. The middle gives \((21,20,29)\); there is no such blue fraction through order eight (enumerating only reflection-fixed tilings for the numerators, then counting their class fibers), not an all-order exclusion. The distinct \((21,220,221)\) would require \(1/21\). The two triangles with odd leg 21 are therefore different questions, not one gate in two labels.

## 2. Exact geometry on the Fermat family: a projective subline is the blue set

Take the increasing tournament on \(N\ge4\) sites and reverse only its extreme arc, from the last site to the first. It has \(s=H=1+2^{N-2}\): apart from the increasing path, a path chooses which intermediate vertices are visited before the back arc, with both runs increasing. The automorphism group is trivial. Every score occurs once except the two pairs at the ends, so the group lies in a product of two groups of order two; no nontrivial tournament automorphism has even order. As a result the reversing anti-automorphism is unique, and is site reflection \(\rho:i\mapsto N-1-i\).

On paths using the back arc, reflection of the presented word exchanges the before/after choices and reflects the interior labels. Thus the action on the subset of before-sites is \(A\mapsto \rho(A^c)\). For odd \(N\) a fixed interior site makes this impossible, so \(b=1\). For \(N=2k+2\), there are \(k\) pairs of interior positions. In binary coordinates \((U,V)\) with \(k\) bits on either side, the action is \((U,V)\mapsto(\bar V,\bar U)\). Replace \(V\) by \(\bar V\) and the action becomes a swap.

Write \(q=2^k\). In a normal basis of \(\mathbb F_{q^2}\) over \(\mathbb F_q\), Frobenius \(z\mapsto z^q\) swaps two coordinates. For this quadratic case, choose any element \(\eta\notin\mathbb F_q\); \(\eta,\eta^q\) are independent, since a scalar relation would give a scalar with square 1, necessarily 1. Identify each \(k\)-bit coordinate with \(\mathbb F_q\) and the increasing path with infinity. This identifies the actual presentation involution with Frobenius on \(\mathbb P^1(\mathbb F_{q^2})\), and its blue set with \(\mathbb P^1(\mathbb F_q)\). In particular
\[
 (s,b)=(q^2+1,q+1).
\]
For \(k=2^{j-1}\) these are **two consecutive Fermat numbers** \((F_j,F_{j-1})\), whether prime or composite. The order-four atom is the first subline \((5,3)\); orders 6, 10, 18, 34 continue \((17,5), (257,17), (65537,257), (F_5,65537)\). This realizes the reflection on the set, not a claim about projective transformations acting on the tournament arcs. Since \(\gcd(q^2+1,q+1)=1\), each pair gives a primitive triangle directly.

## 3. Zeckendorf: one exact transport and one independence result

**Transport under ordered joins.** Choose a fixed strong block \(Q\) whose presentation count is \(p>1\), for example the cyclic five with \(p=3\), or the strong four with \(p=5\). In \(N=\sum_{i\in I}F_i\), assemble the left component word using packets \(Q^{\Rightarrow F_i}\), then mirror that word on the right by reversal and converse. The left word has \(p^N\) presentations, and the whole class has \((s,b)=(p^{2N},p^N)\): once the left tiling is chosen, a reflected tiling forces its right half. So the exact ABC packet widths give
\[
 \beta=p^{-N},\qquad \left(p^N,(p^{2N}-1)/2,(p^{2N}+1)/2\right).
\]
Fibonacci merges are literal equality of reassociated ordered joins of repeated copies of \(Q\); the Zeckendorf no-adjacent rule is the normal-form choice for the packet boundaries, not an extra tournament constraint. On angles this composition multiplies the half-angle tangents, rather than adding the angles. It realizes a thin branch, not all primitive triples.

**The ABC parity cannot be predicted from the right-angle equation alone.** On the consecutive-hypotenuse branch \(u=2m+1,\ v=2m(m+1),\ w=v+1\), the three Ferrers parity signatures have exactly **24 patterns**, all of positive natural density in \(m\). Use the [exact ABC evaluator](../chanpak_fano_ferrers_gain_triangle_20261205/README.md). Write \(\alpha=1/\varphi\), \(L_n=\lfloor(n+1)\alpha\rfloor\), \(e_n=L_{n+1}-L_n\). At a fixed parity of \(n\), its three-color signature is an injective readout of \((L_n\bmod2,e_n)\). By [Weyl's polynomial equidistribution theorem](https://doi.org/10.1007/BF01475864), the two coordinates
\[
 x=\{(m+1)\alpha\},\qquad y=\{(m^2+m+1/2)\alpha\}
\]
are jointly uniform; every nonzero integer linear combination has an irrational leading coefficient. The odd leg gets four possible signatures from \(\lfloor2x\rfloor\) and the next increment. Meanwhile the even leg and hypotenuse get six possible pairs: the parity of \(\lfloor2y\rfloor\) is arbitrary, and their two successive increments are \((0,1),(1,0),(1,1)\), on intervals of fractional lengths \(1-\alpha,1-\alpha,2\alpha-1\), respectively. Both increments cannot be zero since \(2\alpha>1\). Thus each odd-leg signature can coexist with every allowed consecutive pair. The densities are products of the corresponding interval lengths (each parity dividing its length by two). This is for the entire primitive branch; it makes no normality or equidistribution claim about sparse Fermat or tournament subfamilies.

For a concrete indication of what a compressed ABC observer misses, \((15,8,17)\) and \((15,112,113)\) both give \(010,101\) on their two legs in odd/even order, but their hypotenuses read \(001\) and \(111\). The same odd leg and even-leg color do not determine the hypotenuse color.


## 4. A smaller exact search for the missing middle child

If a self-converse tournament has a mirrored component word with left factor \(U\) and middle \(J\), its fraction is \(\beta(J)/s(U)\); the empty middle has fraction one. Since \(s(U)\) is odd, \(s(U)>1\) forces the fraction at most \(1/3\). Consequently **every mixed fraction above \(1/3\) is already realized by a strong self-converse core**, after removing outer components of presentation count one. Searching for \(3/7\), the middle child, therefore needs only strong cores, not all joins. The order-eight replay excludes it through that size but does not show it is absent globally. Here the component decomposition supplies a genuine restriction on realizing the geometric angles.
