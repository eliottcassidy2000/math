# The 55 deformation: Moore pentagons, level-11 shells, and signed Fibonacci diagonals

**Status.** Exact identities, a conditional operator description for a hypothetical degree-57 Moore graph, and a signed refinement of the repo's Fibonacci diagonals. No existence or nonexistence claim. The qualifying background lists are [Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) and [Luo Ming](https://fq.math.ca/Scanned/27-2/ming.pdf).

## 1. Three lists, not one numerical permutation

Use $F_0=0,F_1=1$, $T_k=k(k+1)/2$, and the norm $Q(x,y)=x^2+xy+3y^2$. Put $r(N)=\#\{Q(u)+Q(v)=N:u,v\in\mathbb Z^2\}$. The [previous level-11 session](../level11_palomar_fibonacci_surgery_20261201/README.md) derives $5r(N)=12\sum_{e\mid N,11\nmid e}e+8a_N$ for $N>0$. Here are the actual alignment and the quantities it does not identify:

| Moore degree $d$ | Shift $d-2$ | Common Fibonacci/triangular value $N$ | $(F$ index, $T$ index$)$ | $r(N)$ | Exact contributions by unordered pair of binary norm values |
|---:|---:|---:|:---:|---:|---|
| 2 | $0=F_0$ | 1 | (2,1) | 4 | $(0,1):4$ |
| 3 | $1=F_2$ | 3 | (4,2) | 8 | $(0,3):8$ |
| 7 | $5=F_5$ | 21 | (8,6) | 80 | $(1,20):16,\ (5,16):16,\ (9,12):48$ |
| 57 (conditional) | $55=F_{10}$ | 55 | (10,10) | 16 | $(0,55):8,\ (11,44):8$ |

The last column independently counts vectors of the norm form; both orders have already been counted. It is not a Hamiltonian-path count or the old ternary occupation polynomial. The two lists of Fibonacci values differ, but the last value **55** is exactly the deformation coefficient of the Moore operator (Section 2) and exactly the index that the shell forgets after removing 11 (Section 3). The prior [branch-ring/trade note](../moore_rooted_trade_fibonacci_20261130/README.md) has a separate realization of 55 as a detour-schedule count and excludes it as a fixed-point trace on 56 sheets. Nothing here changes that exclusion.

The earlier three degree values hook into the list in different ways: at degree 3 the two nonconstant eigenvalues have gap 3, and at degree 7 the eigenvalue $-3$ has multiplicity 21. At degree 57 the multiplicities are $1729=19\cdot91$ and $1520=19\cdot80=95\cdot16$. Thus the smaller multiplicity is an exact multiple of both shell sizes, and the two multiplicities divided by 19 differ by 11. These are arithmetic comparisons, **not** a decomposition of the eigenvectors into shell points. The modular operator below is the structural map.

## 2. Modulo 11, degree 57 really has the pentagon's operator

For a degree-$d$ diameter-two Moore adjacency $A$, let $B=A+I$. The radius-two equality gives
$$A^2+A=(d-1)I+J,\qquad AJ=dJ,\qquad B^2-B-I=(d-2)I+J.$$
On the augmentation space $W=\{v:\sum v_i=0\}$, shifting $A$ by $I$ turns the pentagon into a Fibonacci operator exactly. For degree 57 the defect is $55I$. This disappears modulo **both** 5 and 11, but not modulo 121. The numerical 55 also fits the golden norm: for $\phi^2=\phi+1$,
$$7+\phi=\phi\sqrt5(4-\phi),\quad N(7+\phi)=55,\quad
N(7\phi-6)=-55,\quad 7\phi-6=\phi^{-1}(7+\phi).$$
Thus multiplying by a unit of norm $-1$ reverses the oriented norm while keeping the principal ideal fixed. The factors have absolute norms 5 and 11, and $F_{10}=F_5L_5=5\cdot11$. This exhibits the same index-11 golden ideal as in the eleven-square fifth return; it does not identify the signed normal-form lifts of Section 4 with these norm representatives.

Over $\mathbb F_{11}$ the eigenvalues of the degree-57 adjacency $57,7,-8$ reduce to **$2,7,3$**, the three smaller degrees in a different order, and also the exact reduced spectrum of the pentagon. The two roots of $B|_W$ are 4 and 8. Since $4^5=1$ and $8^5=-1$, on either graph
$$R=B^5|_W=5B+3I,\qquad R^2=I.$$
This is the same fifth-return reflection as in the square-packing coordinates. For the hypothetical graph it fixes **1,520** dimensions (the original $-8$ space) and negates **1,729** (the original $7$ space). The ranks are reductions of the rational projector ranks: the eigenvalue gap 15 and the vertex count 3250 are units at 11, so the idempotent image lattices split over $\mathbb Z_{11}$. Equivalently there are 1,520 two-coordinate golden blocks and 209 extra reflected coordinates. In the [rooted branch-zero space](../moore57_branch_rank_and_binary_code_20261201/README.md) the corresponding ranks are 1,463 and 1,672. The same imbalance remains after the removed modes.

In fact for **every** walk length the counts modulo 11 agree with $C_5$ by endpoint relation (equal, adjacent, nonadjacent). Write each $A^k$ in the $\{I,A,J\}$ algebra: multiplication uses only $A^2=(d-1)I-A+J$, $AJ=dJ$, $J^2=(d^2+1)J$, and the parameters agree modulo 11. This is a modular identity of walk counts, not a graph covering or isomorphism. Modulo 121 length two distinguishes them at a vertex, giving 57 versus 2. At 5 one must **not** split off the all-ones vector as if the vertex count were a unit: for either graph $(B-3I)^2=J$ and $(B-3I)^3=0$ mod 5. There is exactly one length-three Jordan block (the rank of the square is 1), not the split fifth-return picture at 11.

For orientation, the real trace gives the familiar arithmetic filter: when $t=\sqrt{4d-3}$ is irrational, the conjugate eigenvalues have equal multiplicity, so $d-d^2/2=0$ forces $d=2$ for $d\ge2$. Otherwise the multiplicity difference is $d(d-2)/t$. Since $16d(d-2)=(t^2+3)(t^2-5)$ and $t$ is odd, integrality implies $t\mid15$. For $t=1,3,5,15$, the degrees are $1,3,7,57$; diameter two excludes 1. Thus there is no search for an extra degree hidden in the numerology.

## 3. What {2,3,11} actually distinguishes

The [earlier packing atlas](../eleven_squares_integer_zeckendorf_atlas_20261201/README.md) compares the golden ring and the level-11 Hecke recurrence at the good prime 3. Use $\alpha=(-1+\sqrt{-11})/2$ with polynomial $X^2+X+3$; $\omega=\alpha+1$ gives the norm $Q$. The same triple of primes gives three precise comparisons:

| Prime | Golden polynomial $X^2-X-1$ | Level-11 prime-3 polynomial $X^2+X+3$ |
|---:|---|---|
| 2 | irreducible, $\mathbb F_4$ | the **same** polynomial mod 2; its nonzero labels form the same 3-cycle |
| 3 | irreducible, $\mathbb F_9$; $\phi^4=-1$, so order 8 | split as $X(X+1)$; multiplication by $\alpha$ erases the zero coordinate |
| 11 | split as $(X-4)(X-8)$ | $(X-5)^2$, a nonreduced ring with a surviving nilpotent |

Thus 2 supplies the common three-color diagonal, 3 separates an eight-state Fibonacci return from a projection, and 11 separates a split reflection from a double-root Hecke return. These are statements about particular operators, not a characterization of 2, 3, and 11 by all their arithmetic appearances.

There is even a **point-by-point reason** that $r(55)=r(5)=16$, not just a Hecke computation. In $\mathbb Z[\omega]$, multiplication by $\sqrt{-11}$ has matrix
$$M=\begin{pmatrix}-1&-6\\2&1\end{pmatrix},\quad M^2=-11I,\quad Q(Mz)=11Q(z).$$
Since $4Q(x,y)=(2x+y)^2+11y^2$ and $-1$ is not a square mod 11, if $11\mid Q(u)+Q(v)$ then **each** of $2u_1+u_2$ and $2v_1+v_2$ vanishes mod 11. These are precisely the conditions that $M^{-1}u,M^{-1}v$ are integral. Hence $(u,v)\mapsto(Mu,Mv)$ bijects the shells at $N$ and $11N$ for every $N\ge0$. The two splits $(0,5),(1,4)$ lift to $(0,55),(11,44)$; the shell forgets an arbitrary number of successive 11-powers.

The elliptic twist sees what that bijection forgets. If $d=\pm 11^am$, $m>0$, $11\nmid m$, the earlier signed level-11 rule is $(m/11)$ when $a$ is even, and $-\operatorname{sgn}(d)$ when $a$ is odd. In particular the twins $+55$ and $-55$ have opposite signs although the unsigned shell cannot tell the difference between their magnitudes. The odd valuations force the distinction in the functional equation, not a statement about the zeros of the Riemann zeta function.

## 4. The signed three-diagonal refinement does the right trick

The [Duck charge](../duck_zeckendorf_20260925.md) uses a two-coordinate binary observer with three nonzero colors. The [three-strand atlas](../session334_switching_compass_and_three_strands_20261114/strands/THREE_STRANDS.md) separately tracks diagonal/gap residue, carry, and historical color. This construction makes the **signed Fibonacci index mod 3** an exact register; it does not rename the historical hand-colored R/K/B word. Compare the earlier [negaFibonacci tricolor exploration](https://github.com/eliottcassidy2000/math/commit/cd9250d7eb2f4a79110b769bc83b716197cead35).

Use nonadjacent binary digits on $G_i=(-1)^{i+1}F_i$ for $i\ge1$, including the distinct signed weights $+1$ and $-1$. There is a unique finite expansion of each integer in this convention. Indeed the legal sums through position $2k$ form the integer interval $[1-F_{2k+1},F_{2k}]$, and through position $2k-1$ they form $[1-F_{2k-1},F_{2k}]$, each without repetition. The starting sets are $\{0\}$ and $\{0,1\}$; adjoining the highest digit translates the interval two positions lower to the adjacent, disjoint interval on the appropriate side. This proves the formulas by induction; they exhaust $\mathbb Z$.

For every even index, the legal normal forms are
$$-F_{2m}=G_{2m},\qquad +F_{2m}=G_1+G_3+\cdots+G_{2m-1}.$$
The latter telescopes by $F_{2j-1}=F_{2j}-F_{2j-2}$. Split the signed sums by index $i\bmod3$, in order $0,1,2$:
* $-55$ gives $(0,-55,0)$ (single index 10);
* $+55=1+2+5+13+34$ gives **$(36,14,5)$** (odd indices 1,3,5,7,9);
* $-21$ gives $(0,0,-21)$; $+21$ gives $(2,14,5)$. This time the twist signs at $\pm21$ **agree**, because 11 is unramified. The signed decomposition can separate integers that the twist observer merges.

The right lift is $L(n)=\sum_i e_i\phi^{-i}$ for the signed digits $e_i$, not just the total or an unordered triple of colors. Since $\phi^{-i}=(-1)^i(F_{i+1}-F_i\phi)$, the $\phi$ coefficient is $n$. The sum lies in $[0,1)$: any sorted nonadjacent support is bounded by the odd-index geometric series, and every finite support has strict inequality. Hence $L(n)=\{n\phi\}$ and $L(-n)=1-L(n)$ for $n\ne0$. At 55:
$$L(-55)=\phi^{-10}=89-55\phi,\qquad L(+55)=1-\phi^{-10}=-88+55\phi.$$
These reduce to distinct classes **$\phi^2,\phi$** in the three-color $\mathbb F_4$, because each index contributes $\phi^{-i}$ and the powers run by index mod 3. They reduce to **$(1,1),(0,0)$** in the two golden coordinates mod 11, since $\phi^{10}\equiv1$. In particular the same signed $\phi$ coefficients both read 0 mod 11, yet the companion coordinate separates them. This is a way to retain the one bit that an unsigned packing shell or a single mod-11 residue loses.

The lift gives this conclusion for every twin $\pm F_{10m}$, not only 55. But it is **not** a finite-state solver for the full twist sign: when $v_{11}(F_{10m})$ is even, the sign uses its first nonzero 11-adic digit after removing the whole 11-part, and [the earlier automaton obstruction](../eleven_squares_integer_zeckendorf_atlas_20261201/README.md) still applies. Here the two signed channels are separated, not the arithmetic of all the infinitely deep ramified inputs.
