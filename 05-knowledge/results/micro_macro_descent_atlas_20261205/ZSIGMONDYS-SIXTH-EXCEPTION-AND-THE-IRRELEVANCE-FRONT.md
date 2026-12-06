# The sixth prime-divisor exception, a literal 63→99 switch, and the spread from 1

## 1. Two meanings of primitive at 63

[Zsigmondy's theorem](https://zenodo.org/records/2131326) gives a new prime at each Mersenne exponent \(n>1\) except 6. Here \(63=2^6-1=3^2\cdot7\), with the orders of 2 modulo 3 and 7 already 2 and 3. The sixth factor \(\Phi_6(2)=3\) is an old prime, not a new source. In general \(\Phi_6(a)=a^2-a+1\): every prime divisor other than 3 has exact order 6 (it divides \(a^3+1\) but not \(a+1\)); the 3-valuation, when positive, is exactly one. Thus \(a=2\) is the unique base \(a\ge2\) where this last factor produces no new primitive prime. This continues [the earlier sixth-layer analysis](../zsigmondy_quartic_tetrahedral_63_20261201/README.md).

The field or six-bit packet still has primitive structure. \(\mathbb F_{64}^{\times}\cong C_{63}\) has \(36=\varphi(63)=6\cdot6\) multiplicative generators: choose a generator in the order-9 part and one in the order-7 part. There are 54 field elements of degree 6 (remove the union of the two proper maximal subfields of sizes 4 and 8, intersection 2), but 18 of those are not generators: six have order 9 and twelve have order 21. Thus “no primitive **prime divisor**” does not mean “no primitive **field element**.” Six free edge bits also give 63 nonzero reversal masks if a field structure is chosen on them; their cubic-order partition into 21 triples is the earlier marked \(\mathbb F_4\) carrier, not automatically a field-dependent labeling of the Hamiltonian paths.

There is an exact tournament replacement for arithmetic primitive-factor language. With ordered join, path counts multiply. Call a realized count greater than one a join atom if it has no factorization into two smaller realized counts greater than one. Then 63 is a join atom: both \(3\cdot21\) and \(9\cdot7\) use a known missing count. In particular every realization of 63 has one nontrivial strongly connected component, up to singleton factors. The absence of a new prime on one side becomes the **necessity of a new tournament generator** on the other side, not an equivalence of prime and tournament primality.

On support \(\{3,7\}\) this is a complete statement. The exact exponent monoid is
\[
S=\langle (1,0),(0,2),(2,1),(0,3)\rangle\subset\mathbb N^2,
\]
via \(3^a7^b\), with just \((0,1),(1,1)\) missing. The atoms are \(3,49,63,343\). Proof: for \(b=0\) use triangles, for \(b=1,a\ge2\) use 63 and triangles, for \(b\ge2\) generate every exponent by 2 and 3 using 49 and 343. See [verified seeds](SEVENFOLD-SQUARE-RIGIDITY-AND-THE-19TH-RECORD.md). These four generators are each necessary by the missing counts. A canonical symbolic factorization is obtained by directing the equalities \(63^2=3^4\cdot49,\ 49\cdot63=3^2\cdot343,\ 343\cdot63=3^2\cdot49^2,\ 343^2=49^3\) left to right. First the number of 63 packets decreases, then the number of 343 packets; the terminal forms are a power of 3 times one 63, or a power of 3 times a power of 49 with at most one 343. The exponent vector determines the form, so rewriting order does not matter. For general primes, every realized \(7p\) with prime \(p\ne7\) is still a join atom; this is why a fixed multiplicative bank cannot prove the general Chan–Pak assertion.

## 2. The additive bridge is an actual move

There is a unique positive square chain with successive gaps 63 and 36: \(1^2\to8^2\to10^2\). The only positive-root square pair with gap 36 has roots 8,10 by factoring \((b-a)(b+a)\). That pins the 63 pair to 1,8 among its three possibilities. Thus \(63+36=99\) is literally \(100-1\) through the intermediate square 64.

There is a direct tournament move on the earlier eight-site 63 seed. Orient labels 0 through 7 forward except \(3,4,7\to0\). Reverse \(1\to4\); the two backward-arc masks in colex order \(01,02,12,03,\ldots\) are 2097224 and 2097352. Both tournaments contain the same directed cycle \(0,1,\ldots,7,0\), so the move stays strong. The exact changes are:
\[
\begin{array}{c|rrrr|r}
&\# C_3&\# C_5&\# C_7&\#\text{ disjoint odd-cycle pairs}&H\\
\text{before}&8&17&6&0&63\\
\text{after}&9&17&11&6&99
\end{array}
\]
There is no third disjoint cycle on eight sites. The odd-cycle formula gives \(+36=2(1+5)+4\cdot6\). A second check enumerates the spanning orders: 10 paths lost, 46 gained, 53 untouched. The 10 lost paths have distinct skeleton orders after removing the two switched endpoints. Of the 46 gained paths, 28 have such a skeleton, and 18 have a new skeleton. Pair each lost path with the gained path in its skeleton with the leftmost new block insertion. Exactly \(18+18\) gains remain, half from each type. To replay, generate the 40320 orders and reject any with a backward consecutive step; compare the two accepted lists by presence of the flipped arc and delete the two endpoints to read the skeleton. The generators of \(C_{63}\) also split \(18+18\) by their sign mod 3, so one can match the signed sets by ordered labels, but no invariant transport of field multiplication into this switch is claimed.

No such \(63\to99\) pair can be explained by factoring off a shared nontrivial ordered-join block. Its height would have to divide \(\gcd(63,99)=9\), but dividing 63 by 3 or 9 asks for 21 or 7. In that sense the literal move repairs the shared arithmetic factor problem by going through a strong board, not by building a forbidden smaller tournament.

For an actual dynamical comparison, \(27,63,99\) lie in \(27\bmod36\). Two plus shortcuts act on them by \((9n+5)/4\), giving \(62,143,224\) with step 81. Two minus shortcuts act on the same starts by \((3n-1)/4\), giving \(20,47,74\) with step 27. This is an exact two-step common-address transfer, not a same-word promise afterward.

## 3. Backward irrelevance: every finite-view row can be hit without checking starts one at a time

On the marked tournament of integer vertices from [the Golay–Bott note](GOLAY-BOTT-AND-THE-PRECISION-SAFE-INFINITE-TOURNAMENT.md), stop at 1. Write \(B_0=\{1\}\) and \(B_{j+1}=B_j\cup T_+^{-1}(B_j)\). The basin \(B_\infty=\bigcup B_j\) is the least set containing 1 and closed under taking predecessors. Equivalently the residual is the greatest forward-invariant set avoiding 1. We do not need a separate independent proof for every vertex admitted to \(B_\infty\); it loses relevance as soon as its outgoing path meets this growing region. A backward symbolic expansion implements exactly this view. See [Applegate–Lagarias on inverse trees](https://websites.umich.edu/lagarias/doc/3x%2B1trees.pdf).

**Whole-cylinder hitting, not cylinder coverage.** Fix any congruence class mod \(2^k3^r\), any prescribed target \(y\) odd and prime to 3, and use the \(k\) shortcut decisions determined by the dyadic part of the class. Pick a representative \(n_0\), put \(z_0=T_+^k(n_0)\), and let \(s\) be the number of odd decisions. Starting from \(n_0+2^k3^r t\) the prefix lands exactly at \(z_0+3^{s+r}t\). To finish with one odd-to-odd jump to \(y\), choose \(a\ge1\) solving
\[
2^a y\equiv 3z_0+1\pmod {3^{s+r+1}}.
\]
Because 2 is a primitive root on every positive power of 3, the exponents are exactly a single class mod \(2\cdot3^{s+r}\). Each sufficiently large exponent in that class gives the distinct positive start
\[
n_0+2^k3^r\frac{(2^a y-1)/3-z_0}{3^{s+r}}.
\]
The vertex just before the final odd jump is actually odd, and the halving count is exact since \(y\) is odd. This supplies an explicit infinite geometric-spacing family of predecessors in the prescribed class, without enumerating that class. There are at most \(s+1\) odd expansions in the whole route to \(y\), no matter how large the exponent used. The same construction with a general odd modulus \(M\) in place of \(3^r\) requires \(2^a y\equiv3z_0+1\bmod3^{s+1}M\); if \(y\) is a unit this is the exact subgroup test on powers of 2, not generally automatic.

Take \(y=1\). Every finite \(2,3\)-adic view is thus hit by the basin. But **if any nonterminating start exists**, there is a nonterminating odd target prime to 3 (take an odd-jump landing), and then the very same construction puts nonterminating starts in every one of those finite views. So a residual, if nonempty, cannot be detected or eliminated just by declaring entire congruence classes good from finitely deep sampling. This is a strengthening of the [earlier universally accessible dyadic tunnel](TWENTY-SEVEN-UNIVERSAL-TUNNELS-AND-BALANCE.md), allowing any prescribed ternary start residue while keeping the dyadic word.

## 4. How fast can irrelevance spread when measured in actual height?

Let \(B^{\mathrm{odd}}_d(X)\) count positive **odd** starts at most \(X\) first reaching 1 in at most \(d\) odd-to-odd jumps. For fixed \(d\ge1\),
\[
B^{\mathrm{odd}}_d(X)=\Theta_d((\log X)^d).
\]
For the upper bound, a length-\(j\) inverse exponents word \(a_1,\ldots,a_j\) ending at 1 determines at most one start. Telescoping \(2^{a_i}y_{i+1}=3y_i+1\) gives
\[
\sum a_i\le\log_2 X+j\log_2(10/3),
\]
since each odd vertex \(y_i>1\) before the landing is at least 3. The number of positive compositions of length \(j\) with sum at most \(A\) is \(\binom{\lfloor A\rfloor}{j}\). For the lower bound choose exponents backwards in \([3,\lfloor\log_2 X/d\rfloor]\). From a target prime to 3, the integrality condition takes one parity class; keeping the predecessor also prime to 3 removes just one out of the three lifts mod 6. Thus each step has \(\Omega(\log X/d)\) choices. All backwards steps increase the height strictly and their value is bounded above by multiplication by \(2^{a_i}\); the endpoints are below \(X\). Distinct words give distinct starting integers because the forward trajectory and its first hit of 1 are unique. The result concerns odd accelerated depth, not the ordinary graph-distance count.

The upper bound further gives \(B^{\mathrm{odd}}_{d(X)}(X)=X^{o(1)}\) for \(d(X)=o(\log X)\) by the standard binomial estimate; adding even starts costs at most another \(O(\log X)\) factor. Thus a fixed number of odd generations can meet all rows at any fixed binary precision (and arbitrary ternary precision using a sufficiently long halving tail) while covering a vanishing fraction in height. A genuine empty-residual proof needs a spreading mechanism across *integer scales*, not just new congruence labels, the absence of new primes, or the existence of arbitrarily long inverse paths.
