# Five terms in every progression for all six figurate families

**Theorem.** For each of the five Platonic figurate sequences and the square pyramids, and every fixed progression \(N\equiv a\bmod m\), a set of positive relative lower density consists of sums of **five positive terms in that sequence**. The six sets need not be the same; no claim of density one or a universal five-term bound is made. The five-term witnesses have two symmetric pairs with the same center and one independent term. This extends the [two-clock overlap theorem](TWO-CLOCKS.md), its [tetrahedral and octahedral progression version](README.md), and the [square-pyramid fifth-shape comparison](../five_to_six_frey_ferrers_20261207/README.md).

## The local-to-density bridge

For a cubic \(P\), use
\[
N=4P(n(q))+U(u)+c q R,\qquad R=x^2+y^2,\qquad U(u)=P(v(u)).
\]
Use \(R\le q^2/100\), so \(n(q)\pm x,n(q)\pm y,v(u)>0\) for the large centers in question. The entries are:

| \(P(n)\) | \(n(q)\) | \(c\) | \(v(u)\) |
|---|---|---:|---|
| \(n(n+1)(n+2)/6\) | \(q-1\) | 1 | \(6u+1\) |
| \(n^3\) | \(q\) | 6 | \(u+1\) |
| \((2n^3+n)/3\) | \(q\) | 4 | \(3u\) |
| \(n(5n^2-5n+2)/2\) | \((q+1)/3\) | 5 | \(2u+1\) |
| \(n(9n^2-9n+2)/2\) | \((q+1)/3\) | 9 | \(2u+1\) |
| \(n(n+1)(2n+1)/6\) | \((q-1)/2\) | 1 | \(6u\) |

The identity follows from \(P(n+x)+P(n-x)=2P(n)+P''(n)x^2\). The local goal is one unit class of \(q\) and one class of \(u\), with an admissible norm class for \(R\), making the displayed total match \(a\bmod m\). Choose odd q prime to m; choose \(q\equiv-1\bmod3\) if the center demands it. Fix these classes with a sufficiently divisible stage modulus \(M\) (multiples to clear the fixed denominators are harmless). For the norm use a fixed factor \(D\) times a unit norm residue, where \(D\) is a sum of two squares; this also lets one impose \(R\equiv0\bmod p^e\) by putting \(p^{2e}\) into D. The splitting rule at an odd prime is elementary: every unit is a sum of two squares locally. For an inert prime the valuation must be even, so one strips an even power; at 2 the unit part must be \(1\bmod4\). In a fixed admissible class of this form there are \(\gg_m Y/\sqrt{\log Y}\) distinct norms up to Y. This is the fixed-modulus [Landau count in arithmetic progressions](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/7C093B8E6F356E6E426FCA77FD737F1F/S0008414X00019003a.pdf/sums_of_two_squares_in_short_intervals.pdf), also after extracting the fixed norm D.

In the first, third and sixth rows \(U\) permutes all powers of 2 and 3: it is respectively \(36u^3+36u^2+11u+1,\ 18u^3+u,\ 72u^3+18u^2+u\). It is linear with unit slope modulo those primes, with unit derivative. Thus match \(a-4P(n(q))\) by the singleton at the 2- and 3-primary parts and require the norm term to vanish there. At every prime \(p\ge5\) dividing m, choose u with \(a-4P(n(q))-U(u)\ne0\bmod p\); U is nonconstant mod p, with degree less than p. Then solve for a unit norm residue through the full required prime power.

For the fourth and fifth rows write \(P(n)=n(\kappa n^2-\kappa n+2)/2\) with \(\kappa=5,9\). Then \(U(u)=4\kappa u^3+4\kappa u^2+(\kappa+2)u+1\), a permutation at every power of 2 and at every odd prime power dividing c. Again the norm can vanish at those primary components. At every other odd prime use a unit norm; the only small-degree caveat is p=3 for the fourth row, where \(U\bmod3\) is still nonconstant (its image is \(\{0,1\}\)). CRT combines the independent singleton choices and norm classes.

## The cube's two exceptional local places

For cubes write \(N=4q^3+w^3+6qR\), with w the singleton index. At odd \(p\ge5\) the preceding unit-norm argument works because \(p\not\mid6q\). At 2, choose the following known norm class and solve for q or w, working to any desired precision.
- \(a\) odd: take \(R=0\) locally and solve for odd w using the bijective cubing map on odd residues modulo \(2^e\).
- \(a\equiv4\bmod8\): take \(R=0\) locally and \(w=0\); solve \(q^3=a/4\) with q odd.
- \(a\equiv2\bmod4\): take \(R=1,w=0\). The polynomial \(2q^3+3q\) is a permutation at 2, so solve \(2q^3+3q=a/2\), with q odd.
- \(a\equiv0\bmod8\): choose q odd and \(w=0\) or 2 locally according as \(a\equiv0\) or \(8\bmod16\). Then \(a-w^3\equiv0\bmod16\), and \(R=(a-w^3-4q^3)/(6q)\) has valuation one with \(R/2\equiv -q^3/(3q)\equiv1\bmod4\). It is an admissible norm after extracting 2.

The cases may be applied to any chosen integer representative of the target residue, imposing more local precision than m when necessary. At 3 choose the sign of q modulo 3 to avoid \(a\equiv4q^3\bmod9\), since \(4q^3\equiv4\) or \(-4\bmod9\). First choose \(w^3\equiv a-4q^3\bmod3\). If the difference \(a-4q^3-w^3\) is nonzero mod 9 then R is a unit. Otherwise w is a 3-adic unit, by the sign choice. Within its fixed class \(w=w_0+3b\), the cube varies over the entire class modulo 9, at higher precision: \((w^3-w_0^3)/9=w_0^2 b+3w_0 b^2+3b^3\) is a permutation modulo powers of 3. Choose the difference to be \(27\bmod81\), giving R valuation two, an admissible norm after extracting 9. These two local repairs are independent by CRT, and both keep q a unit. This avoids requiring the singleton cube itself to permute modulo 9.

## Counting without assuming independent centers

Choose a fixed prime \(q_0\) in the local class of q, and two distinct clock primes \(\ell_1,\ell_2\equiv1\bmod M\) outside all fixed bad primes; Dirichlet's theorem gives these choices. Put \(q=q_0\ell_1^\alpha\ell_2^\beta\), \(\alpha,\beta\ge1\). In addition to its progression class at the local modulus, require the singleton variable \(u\equiv0\bmod q_0\ell_1\ell_2\). Exclude the clock primes dividing \(U'(0)\); the displayed U has \(U'(0)\ne0\) in each row. Along this branch U is injective modulo q: it is injective at each increasing clock prime power by the unit derivative and both values have the fixed residue modulo \(q_0\). Hence among \(1\le u\le q\) there are \(\gg_m q\) distinct channels. Each admits \(\gg_m q^2/\sqrt{\log q}\) distinct norm values respecting the progression class. So one center gives \(\gg_m T^3/\sqrt{\log T}\) targets for \(q\asymp T\); the unrestricted one-center upper bound has the same order.

Use the [two-clock pairwise overlap proof](TWO-CLOCKS.md#2-two-clocks-recover-positive-lower-density); its inputs survive as follows. For q and r, compatible singleton pairs inject into the classes mod \([q,r]\). For a fixed u, possible v lie in at most one class mod \(\gcd(q,r)\) on the branch, by the same prime-power unit slope test. In the overlap majorant one may now drop the extra local progression constraint, so the correction average runs over the full congruence class (length \(r/\gcd(q,r)\)), not an arbitrary subset. Inert primes outside the finitely many primes dividing c and the clocks give the two distinct valuation-one exclusions except if they divide the baseline difference D. The cubic root bound applies to D as a function of v after excluding the finitely many primes dividing the leading coefficient of U. D=0 pairs remain negligible: \(U(u)-U(v)=4(P(n(r))-P(n(q)))\ne0\), the signed difference of arguments divides this number, and fixing it leaves a quadratic equation. Thus the separated-center pairwise bound is \(O_m(T^3/\log T)\). Taking the exponents of one clock separated by a sufficiently large multiple of \(\log\log T\log\log\log T\), and the other clock to put q in \([T,\ell_1 T)\), gives more than \(\sqrt{\log T}\) centers. Cauchy–Schwarz gives \(\gg_m T^3\) targets in the fixed progression up to a constant times \(T^3\), proving positive lower density. The implicit bound can depend on m and a, and does not control any moving modulus or guarantee a prescribed height.
