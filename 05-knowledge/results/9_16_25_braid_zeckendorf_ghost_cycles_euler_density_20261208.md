# The 9–16–25 braid: one carry, three ghost cycles, and a primitive density

Continue the [straight/crossed relay analysis](straight_crossed_neutral_pythagorean_braid_relays_20261208.md), the [Ford/Farey/Ferrers dictionary](ford_farey_ferrers_harmonic_eleven_20261208.md), and the [Berggren/Moore ternary charts](nested_bucket_ternary_moore_cover_berggren_20261208.md).

## 1. Two different carries

For a neighboring swap \(P_i\), take \(R_i(t)=(I+itP_i)/\sqrt{1+t^2}\). Then
\[
R_1(9)R_2(25)R_1(16)=R_2(16)R_1(25)R_2(9)
\]
because the middle **amplitude parameter** is the sum of the two outer parameters. Using \(F_2=1,F_3=2\), the Zeckendorf addresses are
\[
9=F_6+F_2,\quad16=F_7+F_4,\quad25=F_8+F_4+F_2.
\]
The merger is **one** adjacent-row carry \(8+13\to21\); the two rows \(3,1\) pass through untouched. This is an exact Ferrers row-length ledger, not a claim that a Ferrers rectangle makes three moving strands. The labels are the only positive Pythagorean equality of three consecutive squares: \((m-1)^2+m^2=(m+1)^2\) reduces to \(m(m-4)=0\).

In a literal \(5\times5\) cell square, put the \(4\times4\) square at the upper left and the \(3\times3\) square at the lower right. They overlap in a \(2\times2\) square and leave four cells, two in each of the other corners. Those four holes balance the four doubly counted cells. No placement of those two axis-parallel grid squares avoids overlap: their projections overlap in both coordinates.

Once phases are discarded at each gate the count odds are \(81,625,256\), not \(9,25,16\). The missing interaction is \(625-81-256=288=233+55\). In Zeckendorf rows the full correction behaves as
\[
(55+21+5)+(233+21+2)+(233+55)
=2\cdot233+2\cdot55+2\cdot21+5+2
\longrightarrow610+13+2.
\]
A replay uses \(2F_j=F_{j+1}+F_{j-2}\) for \(j\ge4\), then consecutive merges: after expanding the three doubled rows, use \(2\cdot89=144+34\), \(21+34=55,\ 34+55=89,\ 8+5=13,\ 144+89=233,\ 377+233=610\). Standard Zeckendorf normalization algorithms are described by [Ahlbach–Usatine–Frougny–Pippenger](https://arxiv.org/abs/1207.4497).

The normalized count-only defect (left minus right) is
\[
-\frac{288}{82\cdot257\cdot626}(P_1-P_2)
=-\frac{72}{41\cdot257\cdot313}(P_1-P_2).
\]
This is another Pythagorean ladder, and the denominator is not an arbitrary product. The Gaussian norms of \(9+i,16+i,25+i\) give \(82,257,626\). The two odd labels have a factor \(1+i\); removing it halves their norms to \(41,313\). Squaring the Gaussian numbers after removing the common content of the two legs and norm gives primitive triples \((9,40,41),(255,32,257),(25,312,313)\), in the appropriate leg order. Thus the exact braid residual links the original triangle to three different hypotenuses studied in the repository, with the Fermat prime on the even rail.

There is an infinite Fibonacci family of legal amplitude moves: take consecutive Euclid parameters \(a=F_{k+1},b=F_k\), \(k\ge2\), and set \(x=(a^2-b^2)^2,\ y=(2ab)^2\). Then \(x+y=(a^2+b^2)^2=F_{2k+1}^2\). Divide all sides of the underlying triangle by two when \(k\equiv1\bmod3\), the both-odd case. At \(k=2\) the three squared labels are \(9,16,25\).

## 2. All three known ghost cycles are hit by this board

Let \(T_-\) on positive integers halve evens and send odd \(n\) to \(3n-1\). Its odd-only compression divides that numerator by its full power of two. The 9–16–25 amplitudes have one representative reaching each of the three known cycles:

| Label | Route under \(T_-\), with halving chains abbreviated as indicated | Odd cycle | Odd steps; total halvings per lap |
|---|---|---|---|
| \(16\) | \(16\to8\to4\to2\to1\) | \(1\) | \(1;1\) |
| \(9\) | odd-only \(9\to13\to19\to7\) | \(5\to7\to5\) | \(2;3\) |
| \(25\) | already on the seven-cycle | \(17\to25\to37\to55\to41\to61\to91\to17\) | \(7;11\) |

The cycle numerators and denominators have slopes \(3/2,9/8,2187/2048\). Negation carries each to the corresponding cycle of \(3n+1\) on the negative integers, preserving time orientation. Thus this board hits six *signed copies* in the two ghost systems, not six independent orbits of a single system or a classification of all cycles. One rail carries the earlier \(9/8\) mismatch exactly. See [Bernstein–Lagarias on the signed/2-adic setting](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13); the finite cycle and entry words above are checkable by substitution.

## 3. An Euler-density gate that coexists with arbitrarily long finite ghost shadows

The braid carries the same primitivity condition across all three pairs:
\[
\gcd(x,y)=\gcd(x,x+y)=\gcd(y,x+y).
\]
So the shift of viewpoint is integral, not merely numerical. In a uniform large square of positive \((x,y)\), the primitive pair has density \(\prod_p(1-p^{-2})=6/\pi^2\). This is also the squarefree density (one forbidden residue mod \(p^2\) instead of one forbidden pair mod \(p\)). Neither density counts ghost cycles. The exact common structure is the prime-local square budget.

A stronger compatibility holds on the Euclid-parameter board. Pick \(u>v>0\) with
\[
u\equiv 2,\quad v\equiv 1\pmod {2^M}.
\]
Use the squared labels \((u^2-v^2)^2,(2uv)^2,(u^2+v^2)^2\). They agree with \(9,16,25\) modulo \(2^M\). Any prescribed finite initial ghost itineraries, including any fixed number \(L\) of shadow laps, therefore survive for all points in the parameter box if \(M\) is sufficiently large. For example \(M=1+\max(5+3L,4+L,11L)\) suffices for the three words in the table with \(L\) full laps after entry. To verify this, at an odd branch of valuation \(j\), agreement modulo \(2^h\) with \(h>j\) forces the same valuation, and the output agrees modulo \(2^{h-j}\). The initial even rail spends four bits halving before its fixed branch.

Inside that very same dyadic box the relative density of coprime parameters is exactly
\[
\prod_{p>2}(1-p^{-2})=\frac{8}{\pi^2}.
\]
Indeed opposite parity is already built in; each odd prime excludes one residue pair out of \(p^2\) independently by the Chinese remainder theorem. For the limiting product, truncate primes and bound the upper density of pairs hit by any \(p>Y\) by \(O_M(\sum_{j>Y}j^{-2})\): in a box of side \(X\) use \((X/(2^Mp)+1)^2\) for each \(p\le X\); the \(+1\) terms vanish after normalization as \(X\to\infty\). The same proportion holds in the triangle \(u>v\) by lattice point counts for each finite system of congruences and the same tail bound. Each such coprime opposite-parity pair produces a primitive Pythagorean lift. Hence **infinitely many primitive lifts shadow the three ghosts for any fixed depth**, while the size of the address box in the full parameter plane shrinks as depth grows. Shadowing does not mean actually entering a cycle, and the fixed finite-depth density does not imply an infinite-shadow density or a Collatz proof.

Finally, there is a sharp distinction between imposing a valuation itinerary and losing its information. For an odd-only word with total halving depth \(K\), the allowed starts, if any, form one residue class modulo \(2^{K+1}\). Inductively extending the word by a branch of depth \(j\) adds \(j\) bits: over a previous class the preceding affine map has an odd numerator slope, so the new branch hits one of the \(2^j\) extensions. This proves yet again why a finite binary view can have a stable odd-prime density while failing to certify any one unbounded orbit. What transfers to the braid is the marked carry and its mixed response; what does not transfer is global dynamical convergence.
