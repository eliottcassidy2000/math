# Five-term carries, two axes of figurate numbers, and the 7- and 57-simplex rows

This extends [the starting-height construction](../pollock_prescribed_starting_height_20261201/README.md) and [the nine-octahedral proof](../pollock_octahedral_nine_dyadic_20261201/README.md). The main distinction is between preserving the **number of terms** and preserving **all the state variables** used by a particular descent. The two are not equivalent.

## 1. Two bits with five tetrahedral terms: one state bit must move

Use \(F(x)=(x^3-x)/6\). A list is positive when its entries are \(\ge2\). For a list define \(k\) as its size, \(S=\sum x_i,\ Q=\sum x_i^2,\ H=\sum F(x_i)\). Translation by \(t\) acts exactly by
\[
(k,S,Q,H)\mapsto
(k,\ S+kt,\ Q+2tS+kt^2,\ H+tQ/2+t^2S/2+k(t^3-t)/6).
\]
This is a term-budget-preserving state move. The halves in the formula combine to an integer. It explains why equality of \(S,Q\) freezes differences in \(H\), but also lets us **transport a nonzero difference in \(Q\)** instead of discarding the move.

**Sharp obstruction.** Five entries with fixed \(S,Q\) cannot cover all four residues of \(H\bmod4\). In fact the residues of \(S,Q\) modulo 8 suffice for the obstruction. The same applies to shorter lists if padded with zeros.

To see it, for each odd index \(x\), \(F(x)\equiv0\bmod4\) and \(x^2\equiv1\bmod8\). For an even index \(x=2u\), \(F(x)\equiv u\bmod4\) and \(x^2\equiv4(u\bmod2)\bmod8\). If \(j\) of the five indices are odd, then \(Q\equiv j\bmod4\) and \(Q\equiv j+4H\bmod8\). Thus for fixed \(j\), the parity of \(H\) is fixed. The only ambiguous odd counts at fixed \(Q\bmod4\) are \(0,4\) or \(1,5\). In the first, \(j=0\) contributes only \(H\equiv S/2\bmod4\); in the second, \(j=5\) contributes only \(H\equiv0\bmod4\). Hence at most three residues occur.

Three **consecutive** heights really are possible with five terms: the rows below have \(S=10,Q=28\) and heights \(12,13,14\). Translate all rows by any integer \(t\ge2\) to make all terms positive, retaining consecutive heights.
\[
(0,1,3,3,3),\quad(0,2,2,2,4),\quad(1,1,1,3,4).
\]
Six terms attain all four residues with exact guards: the rows
\[
(0,1,2,4,4,4),\ (0,1,3,3,3,5),\ (0,2,2,2,4,5),\ (1,1,1,3,4,5)
\]
have \(S=15,Q=53\) and heights \(31,32,33,34\). Again translate by \(t\ge2\). Six is therefore the minimum for this **particular two-bit task with both guards fixed**, not for representing every integer in the ordinary Pollock problem.

**A controlled carry stays at five.** Keep \(S=24\), but allow \(Q\) to take two neighboring admissible values:
\[
\begin{array}{c|c|l}
H&Q&\text{five indices}\\ \hline
130&132&(3,3,4,7,7)\\
131&134&(2,3,6,6,7)\\
132&132&(3,3,5,5,8)\\
133&134&(2,4,4,7,7)
\end{array}
\]
After common translation, the four offsets from the first height are \(0,1+t,2,3+t\), respectively. So at **every even** \(t\ge0\) we still cover all four residues, using the same five positive slots and a single recorded carry \(\Delta Q/2=0\) or \(1\). There is also an opposite carry: the rows \((2,5,7,8,8),(3,4,7,7,9),(2,6,6,7,9),(3,5,5,8,9)\) have \(S=30\), \(Q=206,204,206,204\), heights \(245,246,247,248\), and translated offsets \(0,1-t,2,3-t\). These two signs cancel if paired in a larger budget; the signs alone do not give a five-term cancellation at arbitrary height.

The exact connection to [AMM 12592](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3) is the choice of what must balance globally. The repo's [cross-shell construction](../../../01-canon/theorems/THM-3336-cross-shell-compression-attains-the-T4-floor.md) attains its deadline by keeping opposite Bernstein deficits rather than forcing each dyadic shell to balance alone. Here forcing \(Q\) to balance in every state loses a whole residue. The reusable next object is a five-term descent that propagates a small carry and has a proof it clears at a seed. No all-integer five-term descent is established here.

## 2. Two axes and the Platonic hinge

* Horizontally, \(P_m(n)=n+(m-2)\binom n2\) changes the number of sides while retaining degree two. The exact global order is \(m\) by the polygonal number theorem.
* Vertically, \(A_d(n)=\binom{n+d-1}{d}\) keeps the simplex shape and raises the degree. Its positive denominations are equivalently \(C_d(x)=\binom xd\) for \(x\ge d\). The exact additive order \(g_\Delta(d)\) is different from Waring's order for \(d\)-th powers. Kamke's theorem guarantees that it is finite, since \(C_d(d)=1\) and the polynomial has no fixed divisor.
* In dimension three, the five regular solids are separate branches, not five summands. Writing each as a filter on \(A_3(n),A_3(n-1),A_3(n-2)\), [Kim's formulas](https://cjhb.site/Files.php/books/%28Uncategorized%29/2022-23/ON%20REGULAR%20POLYTOPE%20NUMBERS.pdf#page=8) are \((1,0,0),(1,4,1),(1,2,1),(1,8,6),(1,16,10)\) for tetrahedron, cube, octahedron, icosahedron, dodecahedron. The coefficient sums \(1,6,4,15,27\) are conversion costs in this simplex model, **not** their additive orders. The cube's order is nine; the tetrahedral five and octahedral seven are separate targets. [Basak–Dong–Saettone–Zaharescu](https://arxiv.org/html/2608.08019v1) give the corrected exact icosahedral and dodecahedral orders 15 and 22. Kim's cross-polytope filter in dimension \(d\) is \((1+z)^{d-1}\); the cube uses Eulerian rather than binomial weights.

There is an exact symmetry transfer at fixed \(d\). Record \(M_j=\sum_i\binom{x_i}{j}\) for \(0\le j\le d\); \(M_0=k\) and \(M_d=H\). Vandermonde gives \(M_j\mapsto\sum_{r=0}^j\binom tr M_{j-r}\), a triangular translation on the full state. To change the top entry by a prescribed \(h\) while fixing \(M_0,\ldots,M_{d-1}\), choose \(h=a_1\cdots a_d\) with positive spacings, and use the even and odd subset-sum index lists \(x+\sum_{i\in I}a_i\). The signed difference is the \(d\)-fold finite difference, whose magnitude is \(h\). Each side costs \(2^{d-1}\) terms. Repetitions are counted and \(x\ge d\) makes everything positive. The cost is \(4\) at \(d=3\), \(64\) at \(d=7\), and \(2^{56}\) at \(d=57\). The same binomial mass occurs in the cross-polytope filter for a literal reason: each first \(d-1\) subset of spacings has exactly one completion to each parity. This is a construction cost, not a lower bound for trades. Newton's identities give the elementary lower bound \(k\ge d\) for a nonzero top change with those lower moments fixed: if \(k<d\), those moments already determine the multiset of \(k\) indices.

## 3. Powers of two and Fibonacci as choices, not just totals

This extends the repo's [Pascal–Fibonacci row/diagonal work](../../../07-reflections/cake-bagel-and-fibonacci-are-one-pascal-triangle-boxeph-S207.md). The fixed-degree weighted counts for the two traversals are
\[
\sum_j\binom mj\binom jd=\binom md\,2^{m-d}\qquad(m\ge d),
\]
\[
\sum_{m\ge0}z^m\sum_j\binom{m-j}{j}\binom jd
=\frac{z^{2d}}{(1-z-z^2)^{d+1}}.
\]
The first marks a \(d\)-subset in a chosen subset; the second marks \(d\) dominoes in a monomer-domino tiling. For the second take the coefficient of \(u^d\) in \(1/(1-z-(1+u)z^2)\). In particular the polygonal weights are obtained by taking the \(d=1\) term plus \(m_{\rm sides}-2\) times the \(d=2\) term in either identity. These are weighted counts, not fixed small-budget decompositions of every power or Fibonacci number.

A separate **budgeted choice** construction is genuinely additive. In the cubic row, choosing exactly \(\ell\) of \(r\) symmetric pairs to split leaves the first two index moments fixed: the split \((c,c)\mapsto(c-1,c+1)\) adds two to \(Q\), preserves \(S\), and adds \(c\) to \(H\). With consecutive centers \(c=a,\ldots,a+r-1\), the \(\ell\)-subset sums range over \(\ell(r-\ell)+1\) consecutive values. Indeed start with the \(\ell\) smallest indices and increment any one without collision until reaching the largest \(\ell\); if no increment is available, the tuple is already maximal. The entire interval costs exactly \(2r\) terms. With two centers of difference \(w_i\) for each digit \(i\), split exactly one center per digit. Then \(4b\) terms realize all subset sums of \(w_1,\ldots,w_b\) relative to one baseline. Binary weights give a consecutive block of length \(2^b\); Fibonacci weights \(1,2,3,5,\ldots,F_{b+1}\), restricted to nonadjacent selections, give a consecutive block of length \(F_{b+2}\) by Zeckendorf.

On the polygonal axis, the change from splitting a pair at unit radius is \(m-2\), independent of center. Thus this center-choice trick collapses: keeping both moments fixes the quadratic total. Instead hold only \(S\) and choose **radii** \(w_i-1,w_i+1\) around one sufficiently large center per digit. The squared-radius difference is \(4w_i\); \(2b\) polygonal terms now encode the same binary or Fibonacci choices along a progression of step \(4(m-2)\). This identifies exactly which state guard changes when moving between axes.

## 4. A single dyadic port in every simplex dimension

Let \(P=2^{\lfloor\log_2 d\rfloor}\), \(r=P-1\). The map
\[
u\longmapsto C_d(r+Pu)
\]
preserves 2-adic distances: for integers \(u\ne v\), the valuation of the value difference is \(v_2(u-v)\). In particular one simplex term can set an arbitrary residue modulo any \(2^b\), on one fixed progression of indices; one more digit requires just one more input bit. For \(d=7\) the progression is \(x=3+4u\); for \(d=57\) it is \(x=31+32u\). Use \(u\bmod 2^b\), then add a multiple of \(2^b\) if positivity requires it. This certifies a residue, not a small enough positive term for a prescribed target.

Proof: factor the product defining \(C_d(r+Pu)\) at the root \(r\). The coefficient of \(u\) is \(\pm P/[d\binom{d-1}r]=\pm1/\binom dP\), a 2-adic unit: the coefficient of \(z^P\) in \((1+z)^d\bmod2\) is one, since \((1+z)^P=1+z^P\bmod2\) and \(0\le d-P<P\). Every other factor after its constant is removed is \(1+Pu/(r-j)\), \(0\le j<d,\ j\ne r\). All \(|r-j|< P\), so these linear coefficients are even 2-adic integers. The polynomial in \(u\) has odd linear coefficient and higher coefficients even. Its divided difference is therefore odd. On the polygonal axis an analogous one-term port exists for odd \(m\) by using \(P_m(2u)\), or for \(m\equiv2\bmod4\) by using \(P_m(u)\). For \(m\equiv0\bmod4\) every term is 0 or 1 modulo 4, so one term cannot be a full port.

## 5. Actual term counts for dimensions 7 and 57

[Kim's table](https://cjhb.site/Files.php/books/%28Uncategorized%29/2022-23/ON%20REGULAR%20POLYTOPE%20NUMBERS.pdf#page=10) reports **numerical** simplex budgets \(5,8,10,13,15\) in dimensions \(3\) to \(7\); these are not claimed here as exact global values. [Yu's polynomial Waring theorem](https://bibliotekanauki.pl/articles/1390683.pdf#page=1) gives the eventual upper bound \(2^{d-1}+4(d-1)\) for these simplex polynomials at \(d\ge6\), because \(C_d(1)=0\) rules out the exceptional shape. This gives 88 at dimension 7 and \(2^{56}+224\) at dimension 57, for sufficiently large targets only.

* **Dimension 7:** The exact maximum through 1,000,000 is 15, first attained at 3137. For example \(3137=1716+792+330+2\cdot120+36+2\cdot8+7\cdot1\); the replay rules out 14. Minimum budgets for \(2^{16},2^{19},F_{25},F_{30}\) are respectively \(6,8,9,8\), with \(F_0=0,F_1=1\).
* **Dimension 57:** \(94,102,997,465,729,885\) needs exactly **169** terms; \(608,056,861\) needs exactly 146. In contrast \(2^{29}\) costs 53 and \(F_{40}\) costs 79. These are absolute lower bounds from specific integer targets, not guesses about the eventual or global order.

The high-dimensional certificate uses a carry obstruction distinct from the dyadic port. For \(A=d+1\) and a prime \(p\mid A\), let \(a=v_p(A)\). For \(1\le j<p^a\),
\[
v_p\binom{d+j}{j}=v_p(A)-v_p(j),
\qquad
\binom{d+j}{j}=(A/j)\prod_{i=1}^{j-1}(1+A/i).
\]
At \(d=57,\ A=58=2\cdot29\), every nonunit denomination with \(1\le j<29\) is divisible by 29. Below the first later denomination, write \(N=29q+r\). Exactly \(r\) ones are forced modulo 29; any additional packet of 29 ones contributes weight one in the normalized problem and costs 29 terms. The other coins are divided by 29 and cost one each. This is an exact rank equivalence. The replay selects the number of copies of the largest normalized coin in descending order and skips the remaining choices once the lower bound from the next denomination exceeds or equals the current best. The bound is monotone as the largest-copy count decreases. Both the optimum and its explicit sum are checked in under a second in the supplied replay; the larger witness uses fewer than 100,000 memoized states.

The takeaway for Pollock is that digit-wise control and a low-budget positive exact representation can be far apart. Dimension 57 admits every dyadic phase in one term, yet already has a target that forces 169. Dimension three is small enough to see the missing state explicitly: the five-term budget can carry both binary choices only if the second moment is allowed to move.
