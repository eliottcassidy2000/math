# A sharp simultaneous height bound for subdivided stars at named centers

Fix distinct positive center labels \(C_1,\dots,C_m\), with **every** sum \(C_i+C_j\), including \(2C_i\), a nonsquare. Prescribe \(r_i\) arms at center \(C_i\), and put \(r=\max_i r_i\). Then an induced disjoint union of these subdivided stars has minimum height
\[
                                 (1+o(1))r^2
\]
as \(r\to\infty\), with the centers fixed. In particular the arm parameter is the largest family, not the total number of arms. For example the theorem applies to centers 3 and 5. This combines the [common density-one port bank](https://github.com/eliottcassidy2000/math/blob/4397c369c1afa6cca5c91c7820709336947c9e8f/research/square_sum_universal_density_one_port_roots_nonsquare_sums_erdos_20261214.md) with a multi-target version of the [single-center prime-gap second moment](https://github.com/eliottcassidy2000/math/blob/ea90b44964f5357d20b2ae6ea984e641c7689211/research/square_sum_center_two_subdivided_star_sharp_16_over_9_erdos_20261214.md). No result is asserted when some center sum is square.

## 1. Guard primes and incidence tests

Fix \(L\ge3\). Choose a guard prime for each unordered pair \(i,j\), including diagonals, at which \(C_i+C_j\) is a nonsquare. Quadratic reciprocity and Dirichlet give arbitrarily large choices. Choose all guards larger than the absolute center differences and \(2m+2\), and order them \(P_1,\ldots,P_s\) so that \(P_k>(2L)(P_1\cdots P_{k-1})^2\). Write \(G=\prod P_k\). In particular every nontrivial product \(\prod P_k^{e_k}\) with \(e_k\in\{-1,0,1\}\) lies outside \([1/(2L),2L]\), by looking at the largest nonzero exponent.

For an index \(t\in[M/L,M]\) at center \(i\), choose a prime \(\ell\in[Q,2Q]\), where \(Q\) is a sufficiently large fixed constant, set \(h=G\ell\), and take the leaf
\[
                       L_i(t)=C_i+h(2t+h).
\]
Let \(Z=4LGQ\). Impose the following finite tests, where \(\delta_j=C_i-C_j\):

1. \(2t+h\) is coprime to every prime at most \(Z\) except the guards, at which it has valuation at most one.
2. For each \(j\ne i\), the integer \(h(2t+h)+\delta_j\) has no prime factors up to \(Z\) except a fixed finite set of small primes, at which each valuation has a fixed bounded allowance. The resulting product allowance \(B_0\) is independent of \(Q,M\).

The intended contact is \((t+h)^2\). Any contact to a port \(w^2-C_j\) yields a positive gap \(g\) with
\[
                  g(2w+g)=h(2t+h)+\delta_j .
\]
Since \(M/L\le w,t\le M\), for \(M\) sufficiently large with \(L,Q,G\) fixed, comparison of the two sides gives \(h/(2L)<g<2Lh\le Z\). If \(j\ne i\), test 2 forces \(g\le B_0\), a contradiction when \(Q\) is large. If \(j=i\), test 1 shows that \(g\) is a product of the guards with exponents between 0 and 2, with at most one factor \(\ell\). The latter is necessary for \(Q>2LG\). The spacing of the guards now forces \(g=h\), so \(w=t\).

A leaf at \(i\) has residue \(C_i\) at every guard. Hence leaf–leaf and center–leaf sums are nonsquares, using the guard for the corresponding pair. Leaves at different centers cannot be equal because the guards exceed all center differences. At the same center, a shared prime gap gives injective labels in \(t\); distinct prime gaps cannot give equal leaf labels, since test 1 forbids the other prime gap from dividing \(2t+h\). Leaves have size \(O_{L,Q,G}(M)\), so they are distinct from all port labels for large \(M\). Their positivity and the exact intended incidences follow directly from the formulas.

## 2. Local preparation of the gap menu

For each fixed \(i\), we show that the two tests admit a choice of \(\ell\) for all but an arbitrarily small fraction of \(t\), by taking \(Q\) sufficiently large. First fix a cutoff \(z\) larger than the guards, the center differences, and \(2m+2\).

At a prime \(p\mid G\), every undesired shifted expression is already a unit since \(\delta_j\not\equiv0\bmod p\). If \(p\nmid t\), the own factor \(2t+h\) is a unit. If \(p\mid t\), choose a unit class of \(\ell\bmod p\) avoiding the single obstruction to valuation exactly one. At \(p\nmid G\), \(p>2m+2\), there are at most \(1+2(m-1)\) forbidden residues of \(\ell\) in the unit group, so one can avoid them all.

For each remaining prime \(p\le2m+2\), first choose a unit class of \(\ell\bmod p\) for which the own factor is a unit (at 2 this is automatic). Inside this class fix \(2(m-1)+1\) distinct small positive integer representatives. At most two can have an excessively large \(p\)-adic valuation in any one of the cross expressions \(G\ell(2t+G\ell)+\delta_j\): otherwise three evaluations vanish modulo \(p^B\), and the Vandermonde determinant times the leading coefficient \(G^2\) is divisible by \(p^B\). Choose \(B\) larger than the valuations of those finitely many nonzero products. The choice is uniform in \(t\), and leaving the own unit class unchanged. There is therefore a representative with all cross valuations below \(B\). This defines the fixed small-prime allowance \(B_0\).

By CRT, after fixing \(t\) in one class of a fixed modulus \(W\) supported on primes at most \(z\), we can choose a fixed reduced class of \(\ell\bmod W\) satisfying these local tests. Include sufficient powers in \(W\) to retain the valuations, and the guard tests involving \(t/p\). All remaining primes \(z<p\le Z\) are handled by the second moment.

## 3. A joint CRT second moment

Let \(\mathcal Q\) be the candidate primes \(\ell\in[Q,2Q]\) in the prepared class, \(n=|\mathcal Q|\). Treat the residues of \(t\) at the remaining primes as independent uniform variables. For \(p\ne\ell\), a fixed candidate gap forbids exactly \(m\) distinct \(t\)-classes:
\[
                    2ht\equiv-h^2-\delta_j\pmod p,\quad j=1,\dots,m .
\]
At \(p=\ell\) only the own factor forbids a class, and the others are units. If \(D_z=\prod_{z<p\le Z}(1-m/p)\), the success probability is \(D_z(1+O_m(1/Q))\). The fixed-modulus prime number theorem and Mertens give \(n\asymp_W Q/\log Q\) and \(D_z\asymp_{z,m,L,G}(\log Q)^{-m}\). Thus the mean number of passing gaps tends to infinity.

For two distinct candidates with gaps \(h,h'\), outside \(p=\ell,\ell'\) the normalized joint success factor is at most 1 unless two forbidden classes coincide. A coincidence implies
\[
 p\mid R_{j,k}(h,h')=h'(h^2+\delta_j)-h(h'^2+\delta_k)
\]
for some \(j,k\). Each such normalized factor is at most \(1+c_m/p\). The exceptional primes \(\ell,\ell'\) contribute only \(1+O_m(1/Q)\). Every \(R_{j,k}\) is a nonzero integer of size \(O_{C,G}(Q^3)\) for distinct candidates and large \(Q\): the term \(hh'(h-h')\) dominates the fixed-offset terms. For fixed \(\ell\), each polynomial in \(\ell'\) is quadratic with unit leading coefficient modulo any one of the relevant primes. Thus, for a squarefree \(d\) supported on these overlap primes, the eligible \(\ell'\) occupy at most \((2m^2)^{\omega(d)}\) classes modulo \(d\).

Expand the product of the \(1+c_m/p\) factors and average. For \(d\le\sqrt Q\), [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) on each reduced class modulo \(Wd\) gives \(O(n(2m^2)^{\omega(d)}/\varphi(d))\) candidates. Nonunit classes do not contribute because \(\ell'>d\). After division by \(n\), the sum of all nontrivial terms here is
\[
 \ll_m \sum_{\substack{d>1\ {\rm squarefree}\\p\mid d\Rightarrow p>z}}
             \frac{(2m^2 c_m)^{\omega(d)}}{d\varphi(d)}
       =O_m(1/z)
\]
by the convergent Euler product. For \(d>\sqrt Q\), the sum of \(c_m^{\omega(d)}/d\) over divisors of the product of the \(R_{j,k}\) is \(Q^{-1/2+o(1)}\) uniformly, by the elementary divisor bound for that nonzero integer of polynomial size. Thus the second moment divided by the square of the mean is at most \(1+O_m(1/z)+o_{W,C,L,G}(1)\), including the vanishing diagonal contribution. The probability of no passing gap is at most \(O_m(1/z)+o(1)\) by the variance inequality.

First choose \(z\) large, then \(Q\) large, then send \(M\) to infinity. All guard tests are periodic in \(t\) with a fixed period at this final stage, so the probability calculation is exactly their natural density. A union bound over centers gives a common fraction \(1-\eta\) of passing indices for every fixed \(\eta>0\), with suitable fixed parameters. No assertion about simultaneous prime values of the shifted expressions is used; they need only pass finite roughness tests.

## 4. Height

Intersect the passing indices with the common density-one root bank for the finitely many offsets \(C_i+C_j\). For sufficiently large \(M\) there are at least \((1-\eta)(1-1/L)M-o(M)\) common roots through \(M\), with independent ports at all centers and no unintended center–port contacts. Attach the leaves just proved and discard entire surplus arms. Ports stay below \(M^2\), leaves are \(O_{C,L,Q,G}(M)\), and the fixed centers are independent by their assumed nonsquare sums. Taking \(M\) large, then \(\eta\downarrow0\) and \(L\uparrow\infty\), proves the upper coefficient 1. The center with \(r\) arms already needs \(r\) distinct positive square roots, giving the matching \(r^2-O_C(1)\) lower bound.
