# Exact Grundy values when Tartan moves must have norm one

Consider the actual Tartan game on a binary tensor: a move toggles a Cartesian product of coordinate sets, with its largest cell occupied before the move. The full game's Grundy value $G$ is the XOR of the nim-products of the basis labels of its occupied cells. Impose one rule on these legal moves: the nim-product of the factor-set addresses must have norm one. There is an all-rung formula for the resulting game. The 17 allowed nimber differences at the eight-bit level retain three bits of the original value. All eight restricted outcomes already occur among boards with **identical integer readings in every row, column and diagonal**. [Incoming full Tartan theorem](../nim_8x8_tartan_tournament_and_fractran_20261211.md) · [The 39 chess readings](GAMES.md)

## A restriction principle for normal play

**PROVED.** Let a finite impartial game have old Grundy map $G$. Fix any undirected simple graph $H$ on the old nimber alphabet (include every nonnegative smaller integer that is needed). Keep a legal move $x\to y$ exactly when $G(x)$ and $G(y)$ are adjacent in $H$. Let $h(v)$ be the mex of the $h(u)$ over adjacent integers $u<v$. The restricted game's Grundy map is $h\circ G$. Indeed $h$ differs at the two ends of each edge, even if the actual game move increases the old nimber. For any $j<h(G(x))$, a smaller neighbor $u$ has $h(u)=j$, and the original Grundy property realizes $u$ by an actual legal move from $x$. This gives precisely the mex condition at $x$. The same argument works in any well-founded game with finite nimbers.

In particular one may choose a symmetric set of allowed XOR differences. On a one-dimensional address, play the strictly decreasing XOR moves with these masks. The result is the winning-code game for a binary family of turning sets, whose Grundy map is binary linear. The restriction principle transfers its value to every tensor dimension. For finite replay one may compute its columns greedily. At $2^i$ take the mex of the values on $2^i\oplus d$ for masks with highest bit $i$. To see the linear extension, for $2^i+r$ any smaller target value differs first at a set bit of the current value. If that bit belongs to the column at $2^i$, its lower options supply the desired difference by a pivot-$i$ move. Otherwise it belongs to the old value at $r$, and induction supplies a lower-pivot move. No legal mask has zero image by the pivot mex. [Conway–Sloane, lexicographic codes and turning sets](https://www2.kenyon.edu/Depts/Math/Aydin/Teach/Sp21/328/Lexicodes.pdf)

## The least bit and the upper quarter of the Conway address

**PROVED.** Let $m=2^j$ with $j\ge1$, $q=2^m$, $k=2^{m/2}$ and take the $2m$-bit Conway nim field $L=\mathbb F_{q^2}$. Its norm-one units form the circle of order $q+1$. In ordinary integer notation write
$$
             \pi(x)=(x\bmod2)+2\left\lfloor x/2^{3m/2}\right\rfloor.
$$
The exact restricted Grundy value is $\pi(G)$ for **every position** whose factor addresses lie in $L$. There are $2\sqrt q$ possible values whenever $G$ is onto. At the initial rung $m=1$ every nonzero address has norm one and the original value is retained. The formula applies equally to composite Fermat circle orders.

Write $M=\mathbb F_q=K(\beta)$ with $K=\mathbb F_k$, and $L=M(\alpha)$. In the standard Conway basis an address is $x=a+b\alpha$ with integer blocks $a,b$ and $b=u+t\beta$ with $u,t$ in $K$. Thus $\pi(x)=\ell(a)+2t$, where $\ell$ is the low bit. Conway's binary product gives $\alpha^2+\alpha=q/2$ and $\beta^2+\beta=k/2$ in nimber notation; both are irreducible quadratic steps. In particular the absolute trace of each right side in its respective base field is one. [Conway–Sloane, nim arithmetic and quadratic powers](https://web.williams.edu/Mathematics/sjmiller/public_html/308406/supplementalreading/ConwaySloane_LexicographicCodesErrorCorrCodesFromGameTheory.pdf#page=14)

The norm equation is $a^2+ab+(q/2)b^2=1$. For $b=0$ its only solution is $a=1$. For $b\ne0$ divide by $b^2$ and use the Artin–Schreier trace criterion. Solutions exist exactly when $\operatorname{Tr}_{M/2}(1/b)=1$, in which case they differ by $b$. For $b\in K$ the trace vanishes. Thus 1 is the sole norm-one mask for which the upper block $t$ is zero.

For each $t\ne0$ both low bits of $a$ occur among the norm-one masks with that upper block. Here is a uniform proof. It suffices to find $b=u+t\beta$ with $\ell(u)=1$ and $\operatorname{Tr}_{M/2}(1/b)=1$, since its two solutions for $a$ then have opposite low bits. Write $z=u/t$, $c=k/2$ in $K$, and $D=z^2+z+c$. Relative trace down to $K$ sends $1/b$ to $1/(tD)$. By nondegeneracy of the trace pairing, $\ell(tz)=\operatorname{Tr}_{K/2}(L_t z)$ for some $L_t\ne0$. Put $f=1/(tD)$ and $\chi(v)=(-1)^{\operatorname{Tr}_{K/2}v}$. The number satisfying both conditions is
$$
   \frac{k-\sum_z\chi(f(z))+\sum_z\chi(f(z)+L_tz)}4
       \ge\frac{k+1-6\sqrt k}4 .
$$
Indeed $D$ has two simple nonrational roots. The smooth curve $y^2+y=f(z)$ has genus one with two rational points over infinity; adding the linear term gives genus two with a single rational ramified point there. The Artin–Schreier genus formula for simple poles and the Hasse–Weil bound give $|1+\sum\chi(f)|\le2\sqrt k$ and $|\sum\chi(f+L_tz)|\le4\sqrt k$. This is positive at every tower size $k\ge256$. For the remaining $k=2,4,16$, the replay checks the required two projected masks for every nonzero $t$ by direct field arithmetic. It tests both projected masks directly; the stronger sufficient odd-$b$ condition can fail at $k=4$. [Artin–Schreier covers and their genus](https://mypage.concordia.ca/mathstat/cdavid/PAPERS/BDFL-TAMS-final.pdf#page=8)

Every legal mask therefore changes $\pi$. To reach a smaller projected value with a different upper block, choose a mask with the requisite upper-block difference and the requisite low bit. The leading changed bit of the full address is in that upper block, so the actual address decreases. To lower just the low bit use the unit 1. This proves mex on the single address; the restriction principle proves the tensor result. The same proof provides a proper $2\sqrt q$-coloring of the undirected circle graph, with equal-size color classes. The Grundy value uses a specified order; minimal chromatic number is a different optimization.

## What the 39 chess readings lose

**FINITE-EXACT, with a common integral fiber.** On an $8\times8$ board, $G\in\mathbb F_{256}$. The 4,335 allowed nonempty rectangles give exactly the three-bit projection of $G$ on bits $0,6,7$, with $2^{61}$ losing boards. Write $D=(x-1)(y-1)(x-y)(xy-1)$ as a signed board. Its four positive and four negative cells have identical integer readings in all four directions. Use copies translated by $(0,1),(0,3),(4,2)$, with zero-based row and column coordinates. The supports are pairwise disjoint. At each translate choose its positive four cells or its negative four cells. This produces eight twelve-stone boards with identical ordinary integer chess readings. Their three restricted Grundy increments under the independent switches are $3,5,4$, which span all three output bits.

For the *full* eight-bit Tartan value, the unique nonzero binary linear functional readable from the line parities has dot mask $26$ (bits $1,3,4$), disjoint from the norm-game projection. The four sets of line parity masks have binary rank 39. Adding the eight full-value bit masks raises this to 46; mask 26 is in the old span. Adding the three restricted masks instead gives rank 42. The integer-fiber construction proves that all restricted values can be lost even when every line reading is supplied in full.

Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/norm_game.py` from the root. The small-board replay forms all the legal masks and takes their pivot mex. The large-rung proof uses the curve estimate and needs no enumeration of its move list.

## How many rotated games recover the original nimber?

For a norm-one unit $t$, prepare a second board by applying the binary matrix of multiplication by $t$ on one full address axis. Multilinearity of the unrestricted Tartan value gives this board the value $tG$. Play the same norm-restricted game on it to read $\pi(tG)$. This is an actual change of the board's occupied cells. The legal decreasing moves on that prepared board supply the readout; simply relabeling the moves on the original position does not implement it.

**PROVED.** The minimum number of chosen norm-one rotations needed to recover every old nimber is **one, two, three, four, four, …** along the quadratic Nim tower, including its composite Fermat rungs. From the 16-bit address field onward any four independent uniform rotations recover the full value with probability greater than one half. At every even-$m$ rung *every* set of $\sqrt q+1$ distinct rotations suffices.

Use $k=\sqrt q$ and the kernel $W=\ker\pi$ of size $k^3/2$. For any nonzero old nimber $x$, the number of rotations hiding it is $|xU\cap W|$, the intersection of the fiber of its norm $v$ with $W$. Every such intersection has at most $k$ points. Indeed in $a+b\alpha$ one must have $b\in K$ and $\ell(a)=0$. For $b=0$ there is one candidate $a=\sqrt v$. For $b\in K^\times$ before imposing the low bit the trace test is
$$
    \operatorname{Tr}_{K/2}\big(\operatorname{Tr}_{M/K}(\sqrt v)/b\big)=1.
$$
If the numerator vanishes there are no such $b$. Otherwise exactly $k/2$ nonzero $b$ work, each with two $a$'s differing by $b$. Some eligible $b$ has low bit one because the entire low-bit-zero part of $K^\times$ has only $k/2-1$ elements. At least one of the $k+1$ candidate points is therefore discarded. This proves the intersection bound and the claim for arbitrary $k+1$ rotations.

Write $m_x=|xU\cap W|$. Double counting gives $\sum_{x\ne0}m_x=(k^2+1)(k^3/2-1)$. After four independent rotations the expected number of invisible nonzero values is
$$
 \sum_{x\ne0}\left(\frac{m_x}{k^2+1}\right)^4
 \le\frac{k^3(k^3/2-1)}{(k^2+1)^3}<\frac12 .
$$
With probability greater than one half the joint linear map has zero kernel. Counting output bits requires at least $\lceil 2m/(1+m/2)\rceil$ tests, which equals four for $m\ge8$. For $m=1$ the game already reads the complete value. For $m=2,4$ the lower bounds two and three are attained respectively by the Conway integer scalars $(1,8)$ and $(1,72,76)$. These controls are in the appropriate norm circles.

**FINITE-EXACT at $8\times8$.** Of the 680 triples of distinct rotations, 476 recover the full eight-bit value; 204 have rank seven. Of the 2,380 four-element sets just 34 fail. Every five work. If the ordinary chess-line readings are also supplied, they provide the one old-value parity with mask 26, and 586 triples then suffice at the level of these joint linear observations. Those two counts of 34 (bad four-probe sets and the Petersen blocks at order 17) measure different sets: no bad four-probe set extends by one unit to a zero-sum five-label Petersen block. The replay tests this possible identification directly. [Petersen blocks](PETERSEN-CIRCLES.md)
