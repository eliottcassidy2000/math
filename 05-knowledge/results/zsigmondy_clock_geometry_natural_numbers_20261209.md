# The number line as a graph of nested return clocks

**PROVED:** every distance \(n>1\) has an exact prime-power clock for every coprime positive base pair \(a>b\); constructive recovery of the unit edges and oriented arithmetic ray from the clock geometry; a sharp tournament-view cost; a stable weight formula and a profinite obstruction. These results are relative to a marked power orbit. They do not claim a unique absolute geometry of the natural numbers or a global height-conductor inequality.

This continues the [Zsigmondy clock and 63 paths](zsigmondy_two_way_clock_marked_63_paths_20261208.md), [strong tournament packets](zsigmondy_strong_packets_square_wedge_20261208/README.md), [six-edge tetrahedral 63](zsigmondy_quartic_tetrahedral_63_20261201/README.md), and [rooted Moore and Berggren clock cuts](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md). The previous [integral comparison tower](integral_comparison_tower_simple_groups_m24_ogg_20261209.md) shows why local congruences need a marked action or a real norm to pick out diagonal integers. The underused ingredient here is **the first period at a given precision**, not just the order seen modulo a prime.

## 1. Construct the geometry from one ratio

Fix \(g=a/b\) with \(a>b\ge1\) coprime. Use the power orbit \(V=\langle g\rangle\subset\mathbb Q^\times\), with origin 1 and a marked ray direction given by \(g\). For each prime power \(p^k\) with \(p\nmid ab\), put a comparison color on a pair \(x,y\in V\) when their reductions agree modulo \(p^k\). Retain the reduction maps between successive \(k\) at each prime. Geometrically, a color is a quotient of the orbit into equal-reduction classes, carrying a cyclic action by multiplying by \(g\). Its period \(d_{p,k}\) is the number of quotient classes, i.e. the length of this directed cyclic orbit. In exponent coordinates \(x=g^i,y=g^j\) this relation is exactly \(d_{p,k}\mid i-j\). A clock below means this actual cyclic quotient, not a path-count necklace from an unrelated tournament.

**Exact birth theorem.** For every \(n\ge1\) and \(p\nmid ab\),
\[
    v_p(\Phi_n(a,b))=\#\{k\ge1:d_{p,k}=n\}.
\]
Proof: \(v_p(a^m-b^m)=\sum_{k\ge1}[d_{p,k}\mid m]\). The factorization \(a^m-b^m=\prod_{n\mid m}\Phi_n(a,b)\) now identifies the two divisor sums coefficientwise by Möbius inversion. No prime dividing \(ab\) can occur in any of these factorizations. For \(n>1\), every complex primitive \(n\)th root \(\zeta\) has \(|a-b\zeta|>a-b\ge1\); their product has absolute value \(>1\). Thus some exact period \(n\) is present for **every** \(n>1\). This last conclusion does not need Bang–Zsigmondy; its stronger prime-level conclusion is what requires the [classical theorem](https://zenodo.org/records/2131326). A prime is primitive at rung \(n\) exactly when the first level \(k=1\) already has period \(n\).

At \(g=2\) the exceptional \(6\) is fully visible: \(2^6-1=63\), the first-level periods of 3 and 7 are \(2,3\), and the **second** level at 3 has period 6. Indeed \(\operatorname{ord}_{9}(2)=6\), and the birth formula gives exactly one new level since \(\Phi_6(2)=3\). Even without level two, the old prime periods 2 and 3 have lcm 6; what fails at prime depth is a **single dedicated witness**, not necessarily recovery from all prime views. More generally the prime-only lcm of periods at rung \(n\) equals \(n\) for all coprime base pairs and \(n>1\) except the \(n=2,\ a+b\) a power of two case. By Bang–Zsigmondy this needs checking only there and at \((2,1,6)\); the latter was just checked, and in the former all primes dividing \(a^2-b^2\) already divide \(a-b\), so all have period 1. Prime-power precision repairs both exceptions.

At the ternary rungs \(n=3^h\) for the base 2, the fresh portion is \(X^2+X+1\) with \(X=2^{3^{h-1}}\). Every prime factor has exact order \(3^h\), not just one choice of factor: the factor is nonzero modulo 3 (since \(X\equiv-1\bmod3\)), and any other prime dividing it gives \(X^3=1\) but \(X\ne1\). The successive birth factors are \(7,73,262657\) at \(3,9,27\). This is a literal ancestry of exact odd cyclic quotients on a ternary exponent chain, not a Collatz or Berggren termination argument.

## 2. Recover the graph and its arithmetic

For distinct \(x,y\) in the actual power orbit, the largest period of an incident color is exactly \(|i-j|\) when \(|i-j|>1\): all incident periods divide it, and the birth theorem gives a color with equality. If there is **no** incident color with period bigger than 1, join the pair by a unit edge. This gives the two-sided path, recovered without supplying exponent coordinates to the observer. The mark \(1\to g\) picks out the nonnegative ray; the first edge and its repeated translations give successor. An equivalent recovery of each positive distance is the lcm of incident periods, with empty lcm 1. Incidence profiles recover divisibility too: the profile for \(m\) is contained in the one for \(n\) iff \(m\mid n\), by the period-\(m\) witness when \(m>1\).

Path concatenation (translate the start of the second segment to the endpoint of the first) gives addition. For multiplication one may use the translation group of the oriented two-sided line: it is generated by the unit step \(T\); the endomorphism \(\mu_n:T\mapsto T^n\) uses the length-\(n\) segment, and \(\mu_m\mu_n=\mu_{mn}\). This is a constructive geometric decoding by paths and their actions, not a claim of first-order definability from the bare successor relation. Forget the colors after decoding and every base pair gives the same marked path and divisibility family. Keep the prime/depth labels and weights and bases need not agree.

**The boundary that distinguishes actual integers.** The clock topology completes the exponent orbit to \(\widehat{\mathbb Z}\), since every modulus occurs, and each individual clock tests divisibility by a finite modulus. On the completion the unit-edge rule now says the difference is a profinite unit, not that it is \(+1\) or \(-1\). Even marking 0 and 1 does not remedy this if only the pairwise congruence relations are preserved. On the \(3\)-adic coordinate add 3 on the entire class \(2+3\mathbb Z_3\), and be the identity off it; on each other coordinate be the identity. This bijection preserves every congruence at every precision and fixes 0 and 1, but takes the diagonal integer 2 to a non-diagonal profile. This holds even if each pair is weighted by its full contact sum, since all the indicator relations are preserved. Hence bare weighted comparisons on the completion cannot define the integer subset.

Keeping the compatible **shift** does remedy this: the directed shift graph has components the cosets of \(\mathbb Z\) in \(\widehat{\mathbb Z}\), and the directed ray from 0 is precisely \(\mathbb N\) with 0. Equivalently in the previous marked projective chart, impose a uniform real bound on the finite-level lift costs. Thus pairwise phases determine the local inverse system; the transport or the real boundedness test determines which compatible profiles are the diagonal integers. This is a distinction a proposed absolute object should get right.

## 3. Tournament cost of an exact period

The same clock is projective: acting by \(x\mapsto gx\) on \(\mathbf P^1(\mathbb Z/p^k)\), take the orbit of \(1\) together with the two fixed anchors 0 and \(\infty\). The orbit is regular of length \(n=d_{p,k}\). Count the minimum size of a rotation-invariant family of ordinary tournaments on these vertices, equivalently the minimum orbit size of one tournament under the rotation. The answer is
\[
                              2^{v_2(n)}.
\]
Indeed an even subgroup of the cyclic rotation group has an involution swapping some vertices of the regular orbit, which cannot preserve the orientation of that pair. Conversely the odd subgroup has no pair-swapping element, so orient each unordered-pair orbit once and transport. A marked clock of odd length can live on one honest tournament; the even part of the clock forces multiple views.

Allowing a tournament and its converse to count as one does **not** improve this number if both anchors are kept: a rotation fixes the ordered anchor pair, so can never act as converse. If at most one fixed anchor is kept, the minimum number of converse pairs is instead \(2^{\max(v_2(n)-1,0)}\). For the lower bound the sign map of a converse-pair stabilizer is a character, with odd kernel, so that stabilizer has 2-part at most 2. To attain the bound take the largest available subgroup with 2-part at most 2. Assign its unique involution negative sign if present. Orient pair orbits by transporting with this sign. This is consistent: a stabilizer that swaps the two endpoints has negative sign (its odd part fixes them); a pointwise pair stabilizer has positive sign since the involution fixes at most one vertex. This proves sufficiency as well as the bound. The rule also applies to the 6-cycle modulo 9: two views with both projective anchors, one converse pair after deleting one anchor.

One can choose to realize an order \(n\) clock inside the determinant-square projective group by using a clock of period \(2n\) and taking the square of the projective transformation on its appropriate orbit. The universal prime-power birth theorem guarantees the period \(2n\) even where first-level primes do not. This connects to the projective symmetry atlas without confusing a permutation's cyclic order, the number of oriented views, or the Hamiltonian-path count of an actual tournament. In particular the 63 strong-component result cited above remains a separate theorem.

## 4. An exact weight law and where it stops

Weight each affirmed \((p,k)\) comparison by \(\log p\). On the actual orbit let \(W(n)\) be the total contact weight at distance \(n>0\), and \(B(n)\) the weight of colors with exact period \(n\). Then
\[
 W(n)=\log(a^n-b^n),\qquad
 B(n)=\log\Phi_n(a,b)=\varphi(n)\log a+\epsilon_n,\qquad
 |\epsilon_n|\le \frac{r}{(1-r)^2},\quad r=b/a.
\]
The first is the integer factorization of the contact count. For the second apply Möbius inversion to \(W(d)=d\log a+\log(1-r^d)\); the absolute sum of the errors over all \(d\ge1\) is at most \(\sum r^d/(1-r)\), the displayed bound. Thus even at the exceptional \(n=6\) the birth weight is positive, and in general it measures a totient-scale amount of fresh weighted depth. No assertion of a large fresh **prime** follows from that weight alone.

Raw \(W\) is not a metric: it is strictly superadditive on positive arguments, since
\[
  (a^{m+n}-b^{m+n})-(a^m-b^m)(a^n-b^n)
  =b^m(a^n-b^n)+b^n(a^m-b^m)>0.
\]
But on a marked power ray its stable length is exactly
\[
            \lim_{j\to\infty} W(jn)/j=n\log a,
\]
so the comparison weight recovers a real path metric after stabilization. This is an exact archetype of the local-to-global normalization sought in the arithmetic project, but uses the multiplicative factorization of a fixed power orbit. In particular no subtraction of independent global height has yet been achieved for unrelated rational points or elliptic isogeny classes. A next sharp test is to ask whether a non-monomial integral comparison can retain a genuine birth decomposition and a stable real cost without simply reducing to a product formula in a cyclic subgroup.
