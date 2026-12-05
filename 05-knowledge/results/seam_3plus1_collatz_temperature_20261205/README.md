# Three single returns and one paired return: seam signs, mod 19, and divisor temperatures

## The signed 3+1 is integral

Start with the paper's eight-seam, eleven-slot graph, using [the specified circuits and their signs](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026/build/X-geometry.tex#L318). This is a connected graph with cycle rank four. Add one oriented edge for each bar, in the order \(03,12,45,67\); treat the edge 03 of the bar as distinct from slot 03. The rank rises to eight. Projection of a cycle to its four bar coordinates has the original slot cycle lattice as kernel. For the four cap polygons, oriented as in the construction, the coordinate rows are
\[
 (1,0,0,1),\quad (0,-1,0,0),\quad (0,0,0,-1),\quad (0,0,-1,0).
\]
This is unimodular: the three single-bar rows recover 12,67,45, then the remaining paired row recovers 03. Therefore the slot cycles and cap polygons give an **integral** rank \(4+4\) decomposition of the extended graph's cycle lattice, not just a mod-2 count. This is a statement about a graph-of-spaces indexing ledger. It does not identify the four-dimensional manifold's homology with that graph.

Hold slot charts fixed and give each bar one relative fiber-reversal bit (in particular both 67 strips must use the same bit). Reduction of the same rows mod two reads the four polygon sign parities. Each unsigned return equals \(-I\), so set all four right-hand sides to 1. This has the unique solution
\[
 (e_{03},e_{12},e_{45},e_{67})=(0,1,1,1).
\]
The other 15 binary assignments fail to close the prescribed torus collars. If two cable strips are allowed independent signs, there is a spurious extra solution. It cannot come from a single cable transport. In a separate calculation the six product seam Euler rows and the two punctured cable rows give 24 section-twist variables, 12 leg-match equations and eight seam equations. The latter add four independent conditions because one sum is redundant per bar. Thus there are exactly eight integer shear degrees of freedom **in this ledger**, two per bar. The replay gives a literal choice of all 24 twists, keeping the earlier bar-45 assignment. Neither this eight nor the \(4+4\) identifies a KO-theory class.

## What eight keeps and what 19 sees

Write \(T(k)=\left(\begin{smallmatrix}k&1\\-1&0\end{smallmatrix}\right)\). The marked \(k\) sequences are \((2,1,2,1),(1,2,1,2),(1,1,1),(0,0)\). The first unit vector travels through integral vectors in the lower half-plane, ending at its negative in every unsigned circuit. Since \(\det(v,T(k)v)=-x^2-kxy-y^2\le0\) for \(k=0,1,2\), the natural lifts with clockwise angular increments in \((-\pi,0]\) make all four circuits have **the same clockwise half-turn**, not only the same terminal matrix. At the unique negative match in each polygon, choose the positive half-turn for the lift of negation: the signed circuit then has winding zero. Choosing the negative half-turn instead winds once and has the other central sign in the double cover. This is auxiliary framing data, not a claim that the paper prescribed a spin lift. Four clockwise quarter-turns close as matrices but wind once in the rotation group; eight close even after passing to this double cover. It is an exact eight-step *analogue* of the earlier arithmetic clock, not [real Bott periodicity](https://www.maths.ed.ac.uk/~v1ranick/papers/abs.pdf).

Over \(\mathbb F_{19}\), the torus direction set is \(\mathbb P^1(\mathbb F_{19})\): 19 affine addresses (which can be represented by the [19-site hexagon](https://github.com/eliottcassidy2000/math/tree/09ecb085b70d61ce297d7f9f02be0d7fdd95e576/05-knowledge/results/moore_1596_hexagon_duality_20261205)) plus one at infinity. In the coordinate \(z=-x/y\) an elementary transfer is \(z\mapsto k-1/z\). Both \(I\) and \(-I\) are the identity on these 20 ports, but one fixes and the other moves all **360 nonzero vector addresses**. So one oriented nonzero vector at a slot distinguishes a signed mismatch that no collection of projective readings can catch. This is an exact finite version of the earlier signed quarter-turn distinction, not a route from 19 to an exotic sphere.

In the square binary-matrix picture, the map \(M\mapsto M+M^\top\bmod2\) on 8-by-8 boards has an off-diagonal symmetric image of dimension 28 and kernel dimension 36 (eight diagonal bits and one bit per unordered pair). A tournament is the special diagonal-zero fiber over the all-one off-diagonal. The seam slot graph is a different fiber, with eleven positions of weight one, not an eight-vertex tournament by itself. If non-slot entries are all set to zero, the 11 independent seam-edge directions are choices; if all pairs must complete to a tournament, the remaining 17 directions are arbitrary relative to the same marked seam mask. The four cycle checks and the four bar signs are extra records. This separates a complete board from the sparse relation it carries; the actual marked 3D seam facets still need to be tagged on the [filled core tournament](https://github.com/eliottcassidy2000/math/tree/5eca7d59158c3c3094f18d95edbc54a105a46fcb/05-knowledge/results/filled_core_tournament_20261205).

## A literal Collatz model of divisor temperature and size price

For either signed shortcut, start with an odd positive integer:
\[
x_+(N)=2N-1 \longmapsto 3N-1,\qquad
x_-(N)=2N+1 \longmapsto 3N+1 .
\]
The actual displacement in either case is N. So agreement modulo m occurs **if and only if** \(m\mid N\). Weight every agreeing multiplication-table size m by \(m^{-s}\). The column total is precisely \(Z_s(N)\); if only odd tables are exposed, multiply their total by \(1+2^{-s}+\cdots+2^{-s v_2(N)}\) to restore the missing binary-primary register. The same exact relation applies to any prescribed word and its nonzero displacement. Prime rescue translates into opposite lifts of the start registers:
\[
x_+(pN)=p\,x_+(N)+(p-1),\qquad x_-(pN)=p\,x_-(N)-(p-1).
\]
This is not just a matching count: monotonicity of the start coordinate transports unpriced record status, and it tells which comparison changes under prime insertion. For example the all-temperature dead parent of the vanished divisor record remains dead on both rails. This does not say the first shortcut returns as an integer, let alone decide general Collatz.

**The sign matters if we price the actual start.** Put \(u=\log N\). The raw log size on the plus rail is \(g_+(u)=\log(2e^u-1)\), strictly concave; on the minus rail \(g_-(u)=\log(2e^u+1)\), strictly convex. If N maximizes \(\log Z_s(N)-\epsilon g_+(u)\), the concave tangent inequality shows N also maximizes the original linear cost at price \(\epsilon g_+'(\log N)\). Conversely an original priced winner remains one on the minus rail: replace \(\epsilon\) by \(\epsilon/g_-'(\log N)\) and use the convex tangent inequality. In set notation,
\[
\{\text{plus-rail priced winners}\}\subseteq\{\text{divisor priced winners}\}
\subseteq\{\text{minus-rail priced winners}\}.
\]
The ordinary records are identical on all three rails. In particular every simultaneous hidden divisor record remains hidden at every raw start price on the plus rail. No reverse inclusion is assumed.

The old exact word \(20+64j\to1+3j\) gives a second example. Its displacement is \(19+61j\), so at positive s the mean odd-table return score along the rail tends to
\[
(1-2^{-s-1})(1-61^{-s-1})\zeta(s+1).
\]
Indeed the congruence for table m has one solution class if \(61\nmid m\), none otherwise. For \(J\) starts the count per eligible m is \(J/m+O(1)\), and m cannot exceed \(O(J)\). The summed error, divided by J, tends to zero for every s>0. At s=0 the mean grows as \((30/61)\log J+O(1)\). This is a precise Euler/temperature distinction: the odd tables select a signed modular return score, whereas the binary word must still be chosen before using that score.

## The remaining both-knob issue

The [fixed-temperature infinitude theorem](https://github.com/eliottcassidy2000/math/tree/e161a59caa94ef0ba2ab5cdca92b2eb733dc56de/05-knowledge/results/prime_suspension_infinitude_20261205) is not the requested simultaneous infinitude. The [exact census](https://github.com/eliottcassidy2000/math/tree/3a648f41edff22d48741f189d0b8b55182de3293/05-knowledge/results/prime_rescue_support_intervals_20261205) gives 162 simultaneous examples through \(10^{24}\), but cannot justify an infinite extrapolation.

There is a sharper unconditional restriction for the earlier s=0 construction. At first-prime wall P, let S be the least priced winner and N the next strict record. By [Erdős's spacing theorem](https://www.renyi.hu/~p_erdos/1944-04.pdf) and \(\log S\gg P\), its log-priced deficit at \(\alpha=\log2/\log P\) is \(O(P^{-c}/\log P)\) for some c>0. Fix a prime q. Its local objective, up to an additive constant, is \(\log u-u\) where \(u=(e_q+1)\alpha\log q\); there is an integer exponent within O(1) of the continuous optimum, losing \(O((\log P)^{-2})\). The local deficit bound and the quadratic maximum give \(e_q=(\log P)/(\log2\log q)+O(1)\) for fixed q. The first missing prime p still has \(p/P\to1\). Hence at zero, the **scaled** prices \((\log P)m\) of the first missing p-slot and the last included 2-slot differ by \(O(1/\log P)\), improving the earlier little-o square-root estimate. In the previous convex-order comparison, on the bounded strip \(u=s\log P\), Jensen first forces \(u\to0\) for any priced exposure. Expanding \(u\coth u\) then gives a positive constant times \(u^2\) against the \(O(1/\log P)\) price difference. Thus **any possible positive-temperature exposure for these N is confined to \(s=O((\log P)^{-3/2})\)**. This is still a window, not simultaneous invisibility.

One concrete sufficient target remains: prove that the record after the least priced winner S at infinitely many prime walls P still omits P. Such an N adds at least one layer beyond S while missing first-layer P, so the strictly shallower-layer comparison excludes every positive temperature, and the zero-temperature wall gap excludes zero. The new bound turns the other route into a small-parameter problem: either produce two opposite crossings inside this strip that miss one another, or show the allegedly supported profile cannot be a strict record. Neither has been established here.
