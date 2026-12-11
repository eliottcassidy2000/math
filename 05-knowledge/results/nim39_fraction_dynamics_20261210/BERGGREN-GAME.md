# A pairing strategy at every depth of the prime Berggren tree

At an odd prime $p$, a projective Berggren parent loses the locally folded branch-cutting game at **every** positive depth exactly in these cases: every parent at $p=3,5$, and the two square roots of $-1$ at primes $p>5$ where those roots exist. An involution exchanges the two branches surviving at an imaginary-unit parent. The same involution makes the game at its own fixed parents equal to one ordinary heap of size equal to the depth. The depth-two spectrum distinguishes 59 from 61 even though each has 56 parents with three distinct children.

## The game on finite branches

The parent $x=[m:n]$ ranges over the actual reduced Euclid addresses in $\mathbf P^1(\mathbf F_p)$. Write $x=m/n$ in the affine chart. The three children are
$$
 A(x)=2-1/x,\qquad B(x)=2+1/x,\qquad C(x)=2+x.
$$
Use their projective matrix values at a pole. At each node keep one outgoing edge per distinct child address. Expand each retained branch independently down to depth $h$. In particular, equal labels encountered under *different* parents at the same level occupy different tree vertices. From this finite grounded tree a player cuts one edge, deleting the entire part it supported. The last player to cut wins. This uses the actual three branches and the local equality relation from the [octahedral sibling determinant theorem](../prime_cycle_surfaces_20261207/OCTAHEDRAL-FORKS.md). A globally identified modular graph would have cycles and different legal moves.

Write $g_h(x)$ for the initial Grundy value. A forest sums by XOR, and placing one stem below a game of value $s$ gives value $1+s$: cutting the stem yields zero, and the other options have values one larger than the corresponding options above it. Induction by mex proves this rule for every finite forest. Thus
$$
 g_0(x)=0,\qquad
 g_{h+1}(x)=\mathop{\bigoplus}_{y\in\{A(x),B(x),C(x)\}}(1+g_h(y)).
$$
The sum takes distinct addresses, even if different addresses have the same game value. Their equal values cancel by XOR.

## Two all-depth protected pairs

**PROVED.** Let $J(x)=(x+1)/(x-1)$. The projective involution has determinant $-2$, so it acts at every odd prime. Matrix multiplication gives $JAJ=C$, $JBJ=B$, and $JCJ=A$ in the projective group. Thus $J$ carries the entire labeled tree at $x$ to the tree at $J(x)$ with $A,C$ interchanged. It respects the local folds. In Euclid coordinates the transformation is $(m,n)↦(m+n,m-n)$; its two Euclidean legs are the original two legs interchanged and multiplied by two.

* If $x^2=-1$, its two distinct children are $2+x$ and $2-x$. The identity $J(2+x)=2-x$ pairs their rooted subtrees isomorphically at every remaining depth. Copying a cut in its partner restores equality and wins as second player. Hence $g_h(x)=0$ for all $h$.
* The fixed points of $J$ satisfy $x^2-2x-1=0$. At each such $x$ the $B$ child is $x$, while $A,C$ are distinct and interchanged by $J$. To see distinctness, a colliding parent belongs to $S=\{0,\infty,1,-1,i,-i\}$, retaining rational elements, by the inherited determinant. $J$ exchanges $0,-1$, exchanges $1,\infty$, and exchanges $i,-i$, so none is fixed. Cancellation leaves $g_{h+1}(x)=1+g_h(x)$ and hence $g_h(x)=h$ for every $h$. This pair exists exactly when 2 is a square modulo $p$.

At $p=3,5$ the set $S$ is the whole line. Every node has precisely two distinct children, so induction shows all modular parents have value zero at every height. At larger primes the depth-two proof below exhausts all common zeroes. A fixed point is sufficient for the height value. At 23 there are further height-value parents, described below.

## Complete census at depth two

**PROVED.** Let $N_j$ count parents of value $j$ at depth two. The table covers every odd prime.

| Prime level | $N_0$ | $N_1$ | $N_2$ | $N_3$ |
|---|---:|---:|---:|---:|
| 3 or 5 | $p+1$ | 0 | 0 | 0 |
| 7 | 0 | 2 | 2 | 4 |
| $p≡3$ mod 4, $p>7$ | 0 | 6 | $p-9$ | 4 |
| 13, 17, 29 | 2 | 4 | $p-9$ | 4 |
| $p≡1$ mod 4, $p>5$, outside the preceding row | 2 | 12 | $p-17$ | 4 |

At depth one, a parent in $S$ has value zero and any other parent has value one. For a parent with two distinct children the two contributions at depth two are 1 or 2, giving zero for an even number of children in $S$ and three for an odd number. For a parent with three distinct children, an odd number in $S$ gives one, an even number gives two. If $p>5$, the children of $0,\infty$ are $2,\infty$, and the children of $1,-1$ are $1,3$. In each pair exactly one lies in $S$, so precisely these four parents have value three. The remaining collision parents are the imaginary units, already paired to zero. This proves the all-depth zero classification.

To count value-one parents outside $S$, put $X=S-2$. The three inverse images of $S$ are $-1/X,1/X,X$. From the target points $\infty,1$ these lists contribute only $0,\infty,±1$. The remaining target points produce $X_0=\{-2,-3,-2+i,-2-i\}$, with nonrational entries omitted, and the multisets $X_0,1/X_0,-1/X_0$. A point outside $S$ has value one exactly when it appears an odd number of times in these lists. At $p>5$ these are the roots, with their multiplicities, of
$$
 P(z)=(z+2)(z+3)(4z^2-1)(9z^2-1)
       ((z+2)^2+1)(5z^2+4z+1)(5z^2-4z+1).
$$
No such root belongs to $S$: the leading coefficient has prime factors only 2, 3 and 5, and $|\operatorname{Res}(P,z(z^4-1))|=2^{34}3^4 5^{10}$. The discriminant is
$$
 \operatorname{disc}(P)=-2^{76}3^8 5^{16}7^4 13^8 17^8 29^8.
$$
Both identities follow by taking pairwise resultants of the displayed linear and quadratic factors and multiplying by the quadratic discriminants. For $p>5$ outside $7,13,17,29$ the roots are simple. Six are always rational. The remaining six are rational exactly when $-1$ is a square, since each of the last three factors splits over the Gaussian field. Direct substitution at the four exceptional primes gives the following sets of odd-multiplicity roots; all other roots there have multiplicity two.

| $p$ | Odd-multiplicity roots |
|---:|---|
| 7 | 2, 3 |
| 13 | 2, 3, 7, 10 |
| 17 | 2, 3, 6, 15 |
| 29 | 2, 3, 14, 19 |

Subtracting the three known counts from $p+1$ gives $N_2$. Thus the 18 slopes at 17 give spectrum $(2,4,8,4)$, while the 20 at 19 give $(0,6,10,4)$. At 59 and 61 the spectra are respectively $(0,6,50,4)$ and $(2,12,44,4)$. The first-fork survivor count 56 agrees in that pair of prime levels. The next layer retains which sibling subtrees can cancel.

## What survives at arbitrary fixed depth

**PROVED.** For each fixed $h≥1$ there is a finite set of bad primes outside which all counts of values other than $h$ are constant separately in the split and inert prime classes of $\mathbf Q(i)$. One explicit sufficient condition is $p>4·3^{4(h-1)}$.

Over $\mathbf Q(i)$ collect the set $S_h$ of inverse images of the six octahedral roots under all branch words of length strictly less than $h$, including the empty word. A parent outside $S_h$ has three distinct children at every fork visible to depth $h$, hence value $h$ by induction. For two genuinely different points of $S_h$, choose integral Gaussian representatives by applying inverse branch matrices to $(x,1)$ or $(1,0)$. Their entries have absolute value at most $3^{h-1}$ because the inverse matrices are unimodular with maximum absolute row sum at most 3. Thus their nonzero determinant has norm at most $4·3^{4(h-1)}$. Omitting prime divisors of these finitely many norms ensures that reduction identifies no two different points. The representatives stay unimodular.

For a parent in $S_h$, whether each child lands in a specified exceptional set $S_j$ at the next level is determined by membership of the parent in that branch's inverse image of $S_j$, already in $S_h$. Local equality of two children is determined by the original octahedral set and its three pair labels. Hence the reduced games have the same values at all exceptional points as in characteristic zero, by induction on the remaining depth. A split prime retains every exceptional point. At an inert prime, only the rational exceptional points descend: each nonreal point and its conjugate are distinct in $S_h$ and remain distinct after reduction. The generic root count then supplies the rest of the $p+1$ parents. This theorem is levelwise; it gives no uniform prime threshold over unbounded depths.

### Exact stable spectrum from three disjoint regions

**PROVED.** In the good-prime range above define $c_0=0$ and $c_j=j⊕(1+c_{j-1})$, using ordinary addition inside parentheses. The complete multiset of values different from $h$ consists of the following families; equal numerical values from different rows have their multiplicities added.

| Parents in the characteristic-zero model | Value at depth $h$ | Multiplicity at a good prime |
|---|---:|---:|
| Four real collision parents | $c_h$ | 4 |
| First hit of $0$ or $-1$ after $d$ moves, $1≤d<h$ | $d+c_{h-d}$ | $2·3^d$ |
| First hit of $i$ or $-i$ after $d$ moves, $0≤d<h$ | $d$ | $2·3^d$ if $-1$ is a square, otherwise 0 |

In particular exactly $3^h+1$ parents differ from height $h$ at a good inert prime, and exactly $2·3^h$ at a good split prime. For example $c_1,c_2,c_3,c_4=0,3,7,12$. At depth three the inert exceptional spectrum is 18 copies of 2, six of 4 and four of 7. A good split level has two additional zeroes, six additional ones and eighteen additional twos.

For the proof, work on the complex sphere before reduction. The open half-plane $H=\{\operatorname{Re}x>1\}$ is forward invariant: $|1/x|<1$ there, and all three children remain in $H$. No parent in $H$ is a collision point. All its depth-$j$ games therefore have value $j$. For an input $y$ with $\operatorname{Re}y<1$, its three inverse branches land in the following disjoint regions:
$$
 C^{-1}y=y-2\in\{\operatorname{Re}x<-1\},\qquad
 A^{-1}y=1/(2-y)\in\{|x-1/2|<1/2\},\qquad
 B^{-1}y=1/(y-2)\in\{|x+1/2|<1/2\}.
$$
These are exactly the three preimages of the open left half-plane $\operatorname{Re}y<1$. Their closures touch only at boundary points (on the sphere). For any site in one of the three open regions, its two other children lie strictly inside $H$. Thus only one branch can carry the defect of its selected descendant, and the two full neighboring branches have equal values and cancel. The new site has value one plus that of its exceptional child.

The four starting defects with real part less than one are $0,-1,i,-i$. None lies in the three open inverse regions. Their distinct inverse branches therefore generate four disjoint rooted ternary trees with precisely $3^d$ sites per root at distance $d$. This argument both rules out loops and separates different first hitting times. The only remaining collision roots are $1,\infty$, and their one-step inverse images are entirely among the four real collision roots. At $0,\infty$ the two children are $2,\infty$; at $1,-1$ they are $1,3$. Each has one child among the four real roots and one in $H$, hence all four have the common value $c_h$. The nonreal seed games have value zero at every depth by the leg-swap pairing. Adding one per unique incoming stem proves all entries of the table. Because $c_j=j$ would force $1+c_{j-1}=0$, no site counted there has the generic value. Every other site has a full ternary tree to the measured depth. Finally reduce the diagram by the injectivity argument above; only the two real trees and the real core descend at an inert prime.

### An exact binary valuation clock inside the ternary tree

**PROVED.** In the characteristic-zero projective model let $c_h$ be the depth-$h$ nimber at any of the four real boundary parents where a collision occurs, namely $0,1,-1,\infty$. Define $H(0)=0$ and $H(n)=\sum_{j=1}^{n}2^{v_2(j)}$. Then
$$
 c_{16n-1}+1=64H(n)\quad(n\ge1),\qquad
 c_{2^r-1}=(2r-4)2^r-1\quad(r\ge4),
 \qquad c_h=2h\log_2 h+O(h).
$$
The finite-prime result has the same values at each fixed depth in the good-prime range above. The growth statement is about the characteristic-zero parents. The extra one in the first identity is exactly the nimber increment obtained by placing a single grounded stem beneath the original game.

Write $v_n=c_{4n}/4$. Its integrality and the following four-step recurrence follow simultaneously from $c_h=h\oplus(1+c_{h-1})$, starting at $c_0=0$. The next three values after $4v_n$ are $4(v_n\oplus n), 4v_n+3,4((v_n+1)\oplus n)+3$. The fourth is four times $(((v_n+1)\oplus n)+1)\oplus(n+1)$. Put $w_n=v_n\oplus n$. Then $w_0=0$, and
$$
 w_{n+1}=1+\big(( (w_n\oplus n)+1)\oplus n\big),
 \qquad c_{4n-1}+1=4w_n\quad(n\ge1).
$$
If $w_n\oplus n$ ends in $\ell$ ones, the increment within the parentheses flips exactly its lowest $\ell+1$ bits. Undoing XOR by $n$ leaves the same bit positions flipped in $w_n$. Hence
$$
 w_{n+1}-w_n=2^{\ell+1}-2(w_n\bmod 2^{\ell+1}).
$$

We claim $w_{4j}=16H(j)$. For the induction step write $v=v_2(j+1)$. The value $16H(j)$ is divisible by $2^{v+3}$. When $v=0$ this follows immediately; for $v\ge1$, every complete group of the nonmultiples of $2^v$ between successive multiples contributes $v2^{v-1}$, and every multiple contributes a multiple of $2^v$. Because $j+1$ is a multiple of $2^v$, this proves $2^{v-1}\mid H(j)$. Now $w_{4j}$ is even and the four consecutive steps of $w$ have sizes
$$
             2,\quad 2^{v+3}-4,\quad 2,\quad 2^{v+3}.
$$
Indeed, at each even step $w$ is even and $\ell=0$. At $n=4j+1$ the current $w$ is 2 modulo $2^{v+3}$, while $n$ is $2^{v+2}-3$ modulo that same modulus. Their XOR ends in exactly $v+2$ ones. At $n=4j+3$ the current $w$ is 0 and $n$ is $2^{v+2}-1$ modulo $2^{v+3}$, giving the same trailing-ones count. The four increments sum to $16\cdot2^v=16(H(j+1)-H(j))$. This starts at zero and proves the first identity.

If $B_n(z)=\sum_j b_j z^j$ is the binary digit polynomial of $n$, then $H(n)=B_n(2)+B'_n(2)$. Indeed,
$$
 H(n)=n+\sum_{j\ge1}2^{j-1}\lfloor n/2^j\rfloor
     =\sum_{j\ge0} b_j(2^j+j2^{j-1}).
$$
Thus the depth subsequence is computed by the two binary digit operations
$$
        (H,n,1)\longmapsto(2H+n+b,\;2n+b,\;1),\qquad b\in\{0,1\}.
$$
Its normalized sequence $H$ has exact 2-regular rank three: its dyadic subsequences lie in the integral span of $H(n),n,1$, and the differences $H(2n)-2H(n)=n$ and $H(2n+1)-H(2n)=1$ recover the other two generators. They are independent since $H(n)/n$ is unbounded. The digit formula gives $H(2^s)=2^s(1+s/2)$, and the floor sum gives $H(n)=\tfrac12 n\log_2 n+O(n)$. For an arbitrary height the nearest preceding index $16n-1$ is at most fifteen steps away; each XOR update changes the value by at most $h+1$, proving the growth estimate. Every depth can also be computed by one binary digit pass followed by at most fifteen original game updates.

For the [dyadic heap-pair board's valuation inventory](GAMES.md#which-nim-histograms-can-a-chessboard-observer-recover), each positive rank $j$ has weight $2^{v_2(j)}+\mathbf1_{2\mid j}$. Its inventory through $n$ is therefore $H(n)+\lfloor n/2\rfloor$. At $n=15$, $H(15)=32$ and seven even ranks supply the difference to **39**. At the corresponding tree height 239 the original collision-parent game has value 2047 and the stemmed game has value 2048. The map measures the valuation sum; the even-rank count is the precise side information required for the board's convention. [Raw XOR recurrence and digit replay](check_berggren.py)

### A geometric first-hit depth with a heavier positive nimber tail

**PROVED.** At depth $h\ge2$ in the stable prime range, exactly $3^{h-1}+1$ parents have nimber strictly above the generic value $h$ in **both** splitting classes. Exactly $2\cdot3^{h-1}$ parents lie below the generic value at inert primes, and $5\cdot3^{h-1}-1$ do so at split primes. All other parents have value exactly $h$.

Indeed $c_1=0$ and $c_j>j$ for every $j\ge2$. The recurrence checks the last inequality through 15. For $16n\le j\le16n+15$, $64H(n)\ge64n>2(16n+15)$, so $c_{16n-1}+1$ already has a set bit above the entire height range. XOR with one of these heights cannot alter any bit that high; incrementing before the next XOR cannot lower the numerical value below that bit's place. Every real first hit with remaining depth $J\ge2$ therefore increases the nimber, and one with $J=1$ decreases it. Every imaginary first hit decreases it. The four real roots and the $2\cdot3^d$ real ancestors at distances $1\le d\le h-2$ give the number above $h$.

Now choose a uniformly random parent *conditional on its value differing from $h$*, along depths tending to infinity with primes in the stable range at each depth. Let $J$ be the height remaining on first hitting a collision parent. For each fixed $j\ge1$, the mass of $J=j$ tends to $2/3^j$. At inert levels the limiting defect $g_h-h$ has the law of $c_J-J$. At split levels it has the equal mixture of $c_J-J$ and $-J$. This follows directly from the $2\cdot3^{h-j}$ sites per sector for $j<h$; the exceptional initial parents have vanishing mass. In particular the fractions of exceptional values above height tend to $1/3$ and $1/6$, respectively.

Both laws have all polynomial moments. Their positive tail has no finite exponential moment of any positive order. More precisely, for either limiting defect $Y$,
$$
   \lim_{u\to\infty}\frac{\log u}{u}\log\mathbb P(Y\ge u)
       =-\tfrac12(\log 2)(\log 3),
$$
where these logarithms are natural. To see this, $c_j-j\sim (2/\log 2)j\log j$, so for any fixed $\delta>0$ and sufficiently large $u$, indices below $(1-\delta)\frac{\log 2}{2}\,u/\log u$ do not exceed $u$, and all indices above $(1+\delta)\frac{\log 2}{2}\,u/\log u$ exceed it. The geometric survival probabilities of $J$ at those two cutoffs give the displayed limit. The nonreal sector contributes no positive mass.

### A reversible two-register system and its ordered-pair decomposition

**PROVED.** Let $H,K$ be any two compatible bijections of the dyadic integers $\mathbb Z_2$: each induces a permutation modulo every $2^s$. Bitwise XOR on $\mathbb Z_2$ means addition of the individual binary digits modulo 2, without carries. Consider the ordered-register update
$$
          T(h,g)=(h+1,K(g)\oplus H(h+1)).
$$
For each $s\ge2$ and $m=2^s$, *every* state modulo $m$ has least period $m$. The $m^2$ states give $m$ disjoint length-$m$ cycles. At modulus two all four states form one cycle. On $\mathbb Z_2^2$ the update is conjugate by a homeomorphism to $(h,u)\mapsto(h+1,u)$. The second coordinate $u$ labels a whole copy of the dyadic adding machine. Any odd affine fractions $H(x)=(ax+b)/d$, $K(x)=(ex+f)/q$ with $a,d,e,q$ odd are examples. Choosing $H(x)=x$, $K(x)=x+1$ and initial $(0,0)$ recovers exactly the real-boundary Berggren nimber sequence. Its reduction modulo $2^s$ has least period $2^s$ for $s\ge2$ and four for $s=1$.

Write $F_j(g)=K(g)\oplus H(j)$. Modulo four, express the low and high bits of $g$ as $(e,z)$. A compatible bijection $K$ acts as $(e,z)\mapsto(e\oplus a,z\oplus b_e)$, for three fixed bits $a,b_0,b_1$. The low bit of $H(j)$ is the parity of $j$ with a fixed optional complement. During the four phases $1,2,3,0$ the successive low bits *before* applying $K$ therefore include two zeroes and two ones: they are $e,e\oplus c\oplus1,e\oplus1,e\oplus c$ for a constant $c$. Both $b_0$ and $b_1$ enter twice. The high bits of $H(j)$ also contribute two ones because $H$ permutes the four residues. Thus both bits return. Modulo two alone, two phases flip the output bit, giving period four there.

Suppose return after $m$ phases is the identity modulo $m$. Working modulo $2m$, let $\tau$ toggle the top bit. Compatibility and bijectivity give $K(g+m)=\tau K(g)$ and $H(j+m)=\tau H(j)$. Hence $\tau$ commutes with every $F_j$, and $F_{j+m}=\tau F_j$. Write $W=F_m\cdots F_1$. The second half of the $2m$ phases applies $\tau^m W=W$. By induction $W$ preserves every two-element fiber over a residue modulo $m$, so $W^2$ is the identity. This proves return for every register at every level. Exactness of the period follows from the clock $h$. For the scalar output alone, adjacent readings give
$$
                      h=H^{-1}\big(g_h\oplus K(g_{h-1})\big).
$$
Thus the output cannot have a smaller period.

At each level $s\ge2$ there is now a unique output $G_s(h,u)$ obtained by starting at $(0,u)$ and advancing to phase $h$. The return identity makes this independent of the representative of $h$ modulo $2^s$. Reductions at different $s$ commute, and for each phase $G_s(h,\cdot)$ is a permutation. Taking compatible limits gives the claimed homeomorphism $(h,u)\mapsto(h,G(h,u))$ and its inverse. In particular the distinguished sequence extends continuously to the dyadic clock, with $G(-1,0)=-1$ for $H(x)=x,K(x)=x+1$.

There is a finite directed graph interpretation using **actual ordered pairs**. At modulus $m$, label the arc $a\to b$ of the complete directed graph with loops by its unique phase $H^{-1}(b\oplus K(a))$. Each phase is a permutation of the vertices, with one incoming and one outgoing arc at every vertex. The $m$ register cycles give $m$ closed trails of length $m$. Each uses every phase exactly once in cyclic order, and the trails partition all $m^2$ arcs because an adjacent output pair determines its phase and full state. Repeated vertices are allowed. At $m=8$ the arcs are the 64 cells of the binary board; a weight-39 board marks exactly 39 of these transitions. With $H=K=\mathrm{id}$ each arc label is the ordinary two-heap nimber $a\oplus b$ of its pair.

Under the Berggren choice, an arc phase is $(a+1)\oplus b$ modulo $m$. Its lowest $r$ bits are all zero precisely on $b-a\equiv1\pmod{2^r}$, and all one precisely on $a+b\equiv-2\pmod{2^r}$. Thus actual sum- and difference-diagonal scans of the original board recover all these phase counts by taking unions of parallel lines; successive differences give the trailing-bit classes. A loop $a\to a$ has phase $(a+1)\oplus a$, which records the carry length in $a+1$ up to the top-bit cutoff. At eight the loop phases in increasing row order are $1,3,1,7,1,3,1,7$. This connects the ternary game's unit increment with the binary board observer through a specified phase function and a direct readout. [Two-register cycle checks](check_berggren.py)

At odd prime levels, following the supplied doubling map through successive dyadic clock lengths gives five consecutive singleton births on the actual folded child relation. The fifth return survives on every register lift and fails the matching projective test modulo each prime square. [Fermat clock and its prime-power boundary](FERMAT-CLOCK.md)

**FINITE-EXACT boundary at 23.** The following partition has a constant multiset of child classes on each row, directly from the three branch formulas.

| Class | Addresses | Child classes with repetition after local address folding |
|---|---|---|
| I | $0,1,22,\infty$ | I, II |
| II | 2, 3 | III, III, III |
| III | 4, 5, 10, 13, 14, 17 | IV, IV, V |
| IV | 6, 7, 9, 16, 18, 19 | IV, V, V |
| V | 8, 11, 12, 15, 20, 21 | I, III, III |

Thus all six sites of IV have $g_h=h$ for all $h$, although only 6 and 19 are fixed by $J$. Here the unmarked local child counts provide additional cancellation not forced by the single projective involution.

Run the independent physical-edge mex checks and the arithmetic replay from the repository root:

```sh
python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_berggren.py
```
