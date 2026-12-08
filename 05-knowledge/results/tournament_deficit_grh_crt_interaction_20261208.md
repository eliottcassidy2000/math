# A nested tournament whose marked triangle deficit reads the zero barrier

A new reduction, not a proof of GRH. This takes the paired-apex comparison and the 2/4/8 contact hierarchy as ingredients. The two main claims are an exact zero-location exponent for a marked unweighted triangle observable, and a sharp obstruction to testing it by all proper CRT shadows.

## 1. One nested tournament, two opposite perspectives

For fixed q, let G be its unit residues and put
\[
R_a(x)=\sum_{n\le x,\ n\equiv a\bmod q}\Lambda(n)(1-n/x),\quad D_a(x)=R_a(2x)-2R_a(x).
\]
Reserve countably many plus and minus vertices in each class. At x show the first \(V_a=\lfloor R_a(2x)\rfloor\) plus and \(U_a=\lfloor2R_a(x)\rfloor\) minus vertices of class a. Both counters are nondecreasing, so the boards at increasing x are induced restrictions of the same tournament, without any rewiring. Orient all base comparisons however desired once. Two fixed apices see opposite signs: \(P\to+\), \(-\to P\), \(Q\to-\), \(+\to Q\); the apex pair's mutual arrow is immaterial.

Keep triangles with exactly one apex and two same-residue base vertices. Equal signs make no directed triangle at either apex. Opposite signs make exactly one across the pair of apices, independently of the base comparison. If \(C_a\) is the marked cycle total and \(M_a\) the number of visible base vertices in class a,
\[
 C_a=U_aV_a,\qquad E_q(x)=\sum_a(M_a^2-4C_a)=\sum_a(V_a-U_a)^2.
\]
The signed counts \(V_a-U_a\) are outdegree minus indegree responses of \(P\) on the named class. Their difference from \(D_a\) is at most 1 per coordinate. This is the fixed-total AM–GM deficit, measured by comparisons rather than assumed independent. The triangle count alone is not the statistic: the total and the residue partition have to remain marked.

## 2. The critical exponent is exact

Write \(\beta_q\) for the supremum of real parts of nontrivial zeros over primitive Dirichlet functions inducing characters mod q (include zeta). Then
\[
 \limsup_{x\to\infty}\frac{\log(1+E_q(x))}{\log x}=2\beta_q.
\]
Indeed, by finite Fourier transformation on G, \(D_\chi=\sum_a\chi(a)D_a\) is formed by the same dilation from the smoothed character-weighted prime sum. An imprimitive character differs from its primitive parent only on powers of a finite set of primes, changing the weighted sum by \(O_q(\log x)\). The once-integrated classical explicit formula gives the sum of \(-x^\rho/(\rho(\rho+1))\) over nontrivial zeros, main term \(x/2\) for the principal primitive function, and \(O_q(1+\log x)\) from the remaining terms. The zero sum is absolutely convergent for each x by the usual zero count. Dilation by 2 minus twice identity cancels the main term. This gives \(D_\chi(x)=O_q(x^{\beta_q})\), and hence the asserted upper bound for E.

In the other direction, for \(\Re s>1\), integrating the response from 1 to infinity against \(x^{-s}dx/x\) gives
\[
 \frac{2^s-2}{s(s+1)}\frac{-L'(s,\chi)}{L(s,\chi)}.
\]
A change of variable in the first term introduces no boundary correction because \(R_\chi(u)=0\) for \(1\le u\le2\). The filter removes the simple pole at 1 for the principal character. None of its own zeros lies in \(0<\Re s<1\): all satisfy \(\Re s=1\). Thus every nontrivial zero in the strip is a genuine pole of the transformed response, also for imprimitive lifts. If the limsup exponent of E were less than \(2\beta_q\), all the character responses would grow strictly slower than \(x^\beta\) for some zero with real part \(\beta\) above half that exponent. The integral would be holomorphic at the alleged pole, a contradiction. This works even if the supremum is not attained.

In particular GRH for q is equivalent to \(E_q(x)=O_q(x)\). The same holds using ordinary primes only in the construction: omitted powers contribute \(O(\sqrt x)\) to each signed response by the elementary Chebyshev bound. The check can be restricted to every eighth integer x, or more generally any unbounded mesh whose gaps are \(O(\sqrt x)\). Away from finitely many breaks on each compact interval, \(0\le R_a'(x)=x^{-2}\sum_{n\le x,\ n\equiv a}n\Lambda(n)\ll1\) by Chebyshev; continuity handles the breaks. Thus extrapolating to the other points costs \(O(\sqrt x)\) in each response, which is allowed at the GRH boundary. This is sampling in the size of the board, not in the character or frequency index.

More information survives in the signed streams. Under GRH the normalized log-time response \(e^{-y/2}D_\chi(e^y)\) equals an absolutely and uniformly convergent trigonometric series plus \(o(1)\). Its mean Fourier coefficient at \(\gamma\) is exactly
\[
 -m_{1/2+i\gamma}\frac{2^{1/2+i\gamma}-2}{(1/2+i\gamma)(3/2+i\gamma)}.
\]
This holds for the rounded tournament degree responses, with no independence hypothesis on ordinates. In prime-only boards the coefficient at frequency zero may change, but no other one does: by PNT in progressions the missing square contribution to \(R_a(x)/\sqrt x\) tends to \((2/3)\#\{b\in G:b^2=a\}/|G|\), and all higher powers are \(o(\sqrt x)\).

The same construction with a single residue class and the sum over prime ideal powers gives the equivalence and critical exponent for the Dedekind zeta function of a fixed number field. The needed integrated explicit formula is given in [Grenié–Molteni](https://arxiv.org/abs/1312.4465); for character smoothing see [the integrated Dirichlet formula](https://research-information.bris.ac.uk/ws/files/67056122/PsiTilde_12_2.pdf). No assertion of a new analytic zero-free region follows from the encoding.

## 3. Exactly what is lost when one forgets a perspective

For pairwise coprime local factors \(q_1,\dots,q_r\) with at least two units each, take a signed array on the product of unit groups, and project to any proper set of factors by summing over the forgotten coordinates. A nonzero array invisible to every such projection must occupy at least \(2^r\) cells. At equality the support is a product of two choices per slot and the entries are a common scalar times the alternating signs. Proof by induction: every nonzero slice in the last coordinate is itself invisible under forgetting any of its remaining coordinates, so it needs at least \(2^{r-1}\) cells. There must be at least two nonzero slices because summing over the last coordinate gives zero. In the equality case there are exactly two slices and they are negatives of each other. Conversely \(\prod_i(e_{a_i}-e_{b_i})\) has the required zero sums and support. Fourier analysis identifies the whole invisible subspace: it is spanned by product characters nonprincipal in *every* slot. For pairwise distinct odd prime factors, these characters have full conductor q.

The \(q=105=3\cdot5\cdot7\) eight-contact example takes coordinates \(+1,-1\) on each factor, with sign equal to the product of the three marks. The positive residues are 1, 29, 34, 41 and the negative residues are 64, 71, 76, 104. All proper projections, including all two-factor shadows, vanish. Adding this eight-contact signed trade to a balanced baseline can therefore create real energy while every proper projection of the signed stream stays the same. This is a statement about allowed relational data, not a claim that the prime stream realizes the trade at a prescribed scale.

## Proof target

The graph part is exact but cannot bound itself: its base tournament can be transitive, random, or anything else, with identical output. What must be leveraged is admission of vertices by the arithmetic filtration. The proper-factor obstruction shows why estimating all lower-conductor marginals cannot close the argument: a new bound must see the full-conductor interaction. The eligible next inequality is a uniform-in-height bound on that highest CRT component, combined with lower-conductor estimates; having only an algebraically correct local cut or framework for adding arbitrary vertices is insufficient.
