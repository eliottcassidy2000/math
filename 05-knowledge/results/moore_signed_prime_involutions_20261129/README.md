# Three prime-to-prime Collatz pentagons act on the four cusps of level 57

The two lists are the positive indices $k$ for which $4k+1$ and $4k-1$ are prime. They identify which sign of $3p\pm1$ has **at least two** factors of two at the prime input $p$. Keeping that sign alone gives strict descent. Keeping both signs and requiring both endpoints to be positive odd primes produces three five-step first returns at 11. Their local arithmetic data give precisely the three nonidentity translations of the four cusps of $X_0(57)$. With the primes encountered on the walks themselves as twist labels, one of the four return states reverses the root number of the elliptic curve 57.a1. The other three preserve it. [Prime gates, odd multiplication rows and cycle classification](PRIME-EDGES.md) · [Cusps, rational orbits and the elliptic curve](ARITHMETIC.md)

## The prime rule and the closed walks it permits

Write $U_e(p)=\operatorname{oddpart}(3p+e)$ for $e=\pm1$. For $p=4k+s$ with $s=\pm1$ one has
$$
 U_s(p)=\operatorname{oddpart}(3k+s)<p,\qquad U_{-s}(p)=6k+s>p.
$$
For example $p=5,13,17,29,37,41$ gives the opening of the plus list, and $p=3,7,11,19,23,31,43$ gives the opening of the minus list. A prime input can have a composite successor. The odd multiplication table modulo a fixed odd modulus supplies the orbit of $3p+e$ under halving. An actual integer step additionally fixes the halving exponent; primality is a further condition. [Exact weighted multiplication tables](../collatz_odd_table_weighted_inverse_20261130/README.md) · [Prime-gate definitions and hostile examples](PRIME-EDGES.md)

For the both-sign, prime-to-prime graph, call a directed closed walk reduced when it never immediately revisits its previous vertex, also at its seam. A prime cycle is primitive up to cyclic rotation. The directed graph has an actual digon $5\leftrightarrow7$ if reversals are admitted. In the reduced convention the seven-vertex recurrent component has the following three first-return words. The final return to 11 is implicit. Each source prime is counted once per step.

| Word | Successive source primes | Product | $a$ | $b$ | $v$ | Translation |
|---|---|---:|---:|---:|---:|---|
| $A$ | $11,17,13,5,7$ | 85,085 | 1 | 1 | 0 | $w_{57}$ |
| $B$ | $11,17,13,19,7$ | 323,323 | 0 | 1 | 1 | $w_{19}$ |
| $C$ | $11,17,13,19,29$ | 1,339,481 | 1 | 0 | 1 | $w_3$ |

This is an infinite family of actual primitive cycles: concatenate the return words and retain the primitive necklaces. The component's unweighted Euler product is $(1-3u^5)^{-1}$. Every closed walk of length at most 10,945 anywhere in the infinite prime-to-prime graph lies in this component. That bound uses exact reachability from all primes through $10^7$ and a rational separation bound for cycles avoiding that interval. Existence of further components with longer cycles is open here. [Proof, primality certificate and independent replay](PRIME-EDGES.md)

The first cusp bit can also be recovered from the old branch signs. If $2^k q=3p+e$ for an edge, reduction modulo 3 gives $(q/3)=(-1)^k e$. Multiplication around a closed walk identifies the product of its branch signs with $(-1)^K(M/3)$, where $K$ is its total halving exponent and $M$ is the product of its vertices with multiplicities. All three pentagons have $K=8$. Consequently the branch sign of every reduced return here is exactly $(-1)^a$. [Independent short-cycle enumeration](../prime_collatz_moore_atkin_lehner_20261130/README.md) · [Total halving exponent and the carry $2^8-3^5=13$](../dyadic29_prime_pentagon_monster_aliquot_20261130/README.md)

## Why the exceptional prime 19 belongs in the calculation

For a walk let $M$ be the product of its source primes with multiplicities and $d$ its positive squarefree part. Write $M=19^t M_0$ with $19\nmid M_0$. Define
$$
 (-1)^a=(M/3),\qquad (-1)^b=(M_0/19),\qquad v=t\bmod2,
$$
where the parentheses denote Legendre symbols. Each bit adds modulo two on concatenation. Here $b$ records the unit part even at ramification. A ramified quadratic extension has no choice between split and inert at that prime. Keeping $v$ prevents assigning a fictitious Frobenius sign there.

The table proves $v=a+b\bmod2$ for every return word. It also gives a vertex check. On the recurrent core after removing the spur $7\to5$, take $h=1$ on $5,17,19$ and zero on the other vertices. On every remaining arc $x\to y$, the contribution of its source to $v+a+b$ equals $h(x)+h(y)$ modulo two. Summing on a closed walk cancels the boundary terms. The excluded digon has product 35 and fails the identity. This supplies a concrete reason for keeping the non-backtracking convention.

**PROVED.** Let $E$ be $y^2+y=x^3-x^2-2x+2$, with conductor 57, and let $\varepsilon(E)$ be its global root number. For every return word in the table,
$$
 \frac{\varepsilon(E^{(d)})}{\varepsilon(E)}
 =
 \begin{cases}
 -1 & (a,b)=(1,0),\\
 +1 & (a,b)=(0,0),(0,1),(1,1).
 \end{cases}
$$
Indeed 3 and 19 are both nonsplit multiplicative for $E$ and all other finite primes are good. For a positive quadratic parameter the relative sign is $(-1)$ to the number of these two primes inert in $\mathbb Q(\sqrt d)$, with $d=1$ giving $+1$. If $v=0$, both symbols are available and $a=b$, so the two signs cancel. If $v=1$, the place at 19 is ramified with residue degree one and only $a$ counts. This is the base-change argument for the original semistable curve. As a function of the completed square the sign takes a negative value at just one corner; no character of the Klein four-group has that sign pattern. For instance $A$ and $B$ individually preserve the sign, but $AB$ reverses it. Multiplying the individual global twist signs would lose information at 19. [Curve, local root numbers and base-change proof](ARITHMETIC.md) · [Independent PARI check of the actual twists](returns.py)

All eight parity choices of the letters have distinct squarefree parameters. Prime 5 reads the parity of $A$, prime 29 reads that of $C$, and prime 19 then determines that of $B$. In the unramified sector the entire list is $1$, $85{,}085$, $203$, and $5\cdot11\cdot13\cdot17\cdot29$. For the single pentagon $A$, both local quadratic pairs are nonsplit. The product of their signs is positive although moving by $w_{57}$ changes the cusp. A four-cusp lift of this single cycle has two primitive returns of length ten. A two-sheeted lift using only the positive root-sign ratio on this unramified pentagon has two returns of length five.

## The exact distribution on prime cycles

The length supplies exactly the bit needed to recover the twist itself. Write $x,y,z$ for the parities of the occurrences of $A,B,C$ and $t=m\bmod2$ for the parity of the number of returns. Then $a=x+z$, $b=x+y$, and $t=x+y+z$ over $\mathbb F_2$. Inverting gives $(x,y,z)=(t+a+b,t+a,t+b)$. Thus a cusp translation and length modulo ten specify the entire squarefree twist parameter. Forgetting the length pairs each parameter with the one obtained by toggling all three letters. The primitive words $AB$ and $C$ already distinguish the two cases over the same translation $w_3$, with twist parameters $95$ and $1{,}339{,}481$.

Identifying the four cusps $P_1,P_3,P_{19},P_{57}$ by the bits of their denominators, the map from a return word to $w_3^a w_{19}^b$ acts by translation. Each first return takes a cusp to exactly one of its three different neighbors. The transfer matrix at 11 is $J_4-I_4$ and has eigenvalues $3,-1,-1,-1$. With $m$ first returns the number of based words ending at the original cusp is $(3^m+3(-1)^m)/4$. Each other cusp gets $(3^m-(-1)^m)/4$. In particular the Euler product of the four-sheeted return graph is
$$
 \frac{1}{(1-3u^5)(1+u^5)^3}.
$$
It counts primitive walks in the lifted graph. At words with $v=1$ the cusp translation still uses the specified unit-part rule. Its interpretation as an actual pair of unramified Frobenius actions requires $v=0$.

For primitive cycles let $\pi_m^-$ count those of length $5m$ whose twist reverses the root number. Repetitions an even number of times return to the identity in the group. Möbius inversion for the one nonzero state $(1,0)$ gives
$$
 \pi_m^-=\frac1{4m}\sum_{\substack{j\mid m\\j\ {\rm odd}}}\mu(j)
       \bigl(3^{m/j}-(-1)^{m/j}\bigr),\qquad
 \pi_m=\frac1m\sum_{j\mid m}\mu(j)3^{m/j}.
$$
Hence $\pi_m^-/\pi_m\to1/4$. The analytic family here is finite: the words repeatedly select the same eight elliptic twists. Length weights give a $3:1$ split in **relative** root signs on this component. Across individual prime twists $p\nmid114$ ordered by size, each of the two address lists gives a $1:1$ split by the prime number theorem in progressions. Goldfeld's all-squarefree twist family uses a third averaging rule. Katz–Sarnak statistics require a specified growing family and its low-lying zeros. None of those zero statistics is inferred by this four-state count. [Goldfeld family and Katz–Sarnak sources](ARITHMETIC.md) · [Direct primitive-word enumeration](returns.py)

There is also an arithmetic substitute for the length bit. The three divisor parities $(v_3(d),v_5(d),v_7(d))\bmod2$ on the level-105 cusp cube are $(0,x,x+y)=(0,x,b)$, directly from the three prime lists. Thus the words visit a face of that cube. Its 7-coordinate repeats the level-57 bit $b$, while its 5-coordinate distinguishes the pair of twists over each level-57 translation. Given $a,b$ and just this 5-coordinate $x$, one recovers $y=b+x$ and $z=a+x$. This identifies one additional prime-divisibility test sufficient to recover the twist when length is discarded. [Level-105 cusp cube and the independent-switch construction](../cusp105_cube_moore57_eight_sheet_20261130/README.md)

### Lifting before removing immediate reversals gives a different answer

The preceding Euler product takes the reduced returns downstairs and then lifts them. In the raw directed graph the arrows $5\to7$ and $7\to5$ carry different cusp translations. Their sum is $(1,0)$. Starting over 5, two steps return to 5 on a **different** sheet. Four steps make a primitive directed square upstairs. There are two such squares. Neither projects to a reduced base walk.

In general, for a finite regular voltage cover of a directed graph, exclusion of immediate **vertex** reversal commutes with projection precisely when opposite arrows on each reciprocal pair carry inverse group elements. A two-step return downstairs then returns to the very same lifted vertex. If the two-step product has order $r>1$, going around that digon $r$ times instead gives a primitive reduced lift of length $2r$ in each sheet orbit. An undirected Moore signing assigns the same involution to an edge in both directions, so it satisfies the criterion. The source-prime labels of this Collatz digon violate it.

There are no opposite arcs at all in the raw four-sheet lift of the seven core vertices. Hence its reduced zeta upstairs is its full directed-walk zeta. Its reciprocal polynomial is
$$
 (1-u^2-3u^5+u^7)(1-u^2+u^5+u^7)(1+u^2+u^5+u^7)^2.
$$
To see this, decompose by the four characters of the cusp group. The base digon has the same translation as letter $C$, and these two cycles form the sole disjoint pair among the four simple directed cycles. Thus every character block contributes $+u^7$ to its determinant. The three nonidentity translations have character sum 3 for the trivial character and $-1$ for each other character. This gives the four displayed factors. The checker constructs the 28 vertices literally and recovers the full determinant from the traces of its adjacency powers. [Exact order-of-operations check](returns.py)

## One prime on the Fricke square and the tournament tiling

For a single prime $p\nmid114$, set $s=(-1/p)$, $\lambda_3=(p/3)$, $\lambda_{19}=(p/19)$ and $\tau=\lambda_3\lambda_{19}$. Quadratic reciprocity gives $\tau=(57/p)$ since $57\equiv1\bmod4$. The positive twist has relative sign $\tau$. The signed prime discriminant $p^*=sp$ gives relative sign $(-57/p)=s\tau$ by the usual coprime twist formula, since its primitive Dirichlet character is $n\mapsto(n/p)$. The eight triples $(s,\lambda_3,\lambda_{19})$ occupy nine of the 72 reduced classes modulo 228 each.

The rational Fricke matrix and sign change act on an auxiliary projective line by $W(z)=-1/(57z)$ and $J(z)=-z$. They commute projectively and are involutions. On $\mathbb P^1(\mathbb F_p)$ the fixed-direction counts are
$$
 \#\mathrm{Fix}(W)=1+s\tau,\qquad \#\mathrm{Fix}(JW)=1+\tau .
$$
The two equations are $57z^2=-1$ and $57z^2=1$, and zero and infinity are interchanged. These are fixed directions of the matrices. Fixed points of the Fricke automorphism on the modular curve involve the modular-group quotient and are a different counting problem. On the upper half-plane the real involution is $z\mapsto-\bar z$. Conjugating the signed branch matrix $\left(\begin{smallmatrix}3&e\\0&2^k\end{smallmatrix}\right)$ by $J$ replaces $e$ by $-e$, while conjugating by $W$ gives $\left(\begin{smallmatrix}2^k&0\\-57e&3\end{smallmatrix}\right)$ projectively. The latter is a reciprocal-coordinate description. It preserves neither the positive-prime domain of a Collatz step nor its halving rule.

For the literal tournament take the path $0\to1\to2\to3$, fix the arc $3\to0$, and use the backward orientations of $02,13$ as the bits $a,b$ corresponding to $\lambda_3,\lambda_{19}$. The four tilings form a square of labelled tournaments. The cusp involutions flip the first and second bit respectively under this identification; neither translation fixes a cusp. Reversing the vertex order and all arrows induces the mirror $R(a,b)=(b,a)$. Thus the positive-twist sign is $+1$ exactly when this framed tiling is mirror-fixed. For the signed discriminant use $R$ on the $4k+1$ rail and the mirror followed by both flips on the $4k-1$ rail. The fixed-tiling test then reads $s\tau$. In this representation $w_{57}$ flips both bits, while the mirror exchanges axes. The mirror is a symmetry of the labelled square; interchanging the primes 3 and 19 is not part of the claimed modular-curve action. The excerpted three-return graph moves by either side flip or the diagonal. [THM-280, grid reflection and converse](../../../01-canon/theorems/THM-280-grid-reflection-is-complement.md) · [THM-4733, marked tiling squares and distinct reflections](../../../01-canon/theorems/THM-4733-divisor-plane-of-p2qr-versus-the-marked-path-tiling-cube-3-4-3-and-4-2-4-reflections.md)

**FINITE-EXACT boundary for ranks and zeros.** The primes 109 and 1,021 agree even modulo 912. Both have $\lambda_3=+1,\lambda_{19}=-1$, absolute root number $+1$, and two prime successors. The signed halving exponents are $(3,1)$ for both. The respective plus/minus successor pairs are $(41,163)$ and $(383,1531)$. Despite agreeing on this entire local comparison, the two elliptic twists have Mordell–Weil ranks **2 and 0**. PARI's descent returns coincident lower and upper bounds in each case. Moreover, for its rational plus modular symbol $\varphi$ of $E$, the exact sums
$$
 \sum_{a=1}^{p-1}(a/p)\,\varphi(\{\infty,a/p\})
$$
are 0 and 4 in the same normalization. By the Birch–Stevens formula these are nonzero normalizing factors times the respective central twist values. The first analytic rank is therefore at least two by its even sign, and the second is zero. This gives a pair where the global modular-symbol evaluation distinguishes what the local phase and prime-edge tests lose. [Exact replay with PARI](returns.py) · [PARI rank bounds](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank) · [Birch–Stevens formula, Petridis and Risager](https://discovery.ucl.ac.uk/id/eprint/1551347/1/Petridis_10.1007%252Fs00222-017-0784-7.pdf)

## What survives on the Moore graph and on quadratic orbits

The four tournament tilings all have exactly five Hamiltonian paths. Cyclically rotating the four labelled boundary vertices sends the diagonal bits $(a,b)$ to $(1-b,a)$ and cycles through all four choices. In the $(0,0)$ choice the four rotations of the boundary path and $1,3,0,2$ give all five paths, as direct enumeration confirms. An ordered sum of $j$ such tiles has exactly $5^j$ paths, since a Hamiltonian path must visit the blocks consecutively in order. Thus even an arbitrary succession of the cusp moves on these tiles cannot force the prime and sevenfold counts needed by Chan–Pak. The earlier construction uses the incidence of disjoint marked odd cycles to control that count. [Marked target witnesses and the missing disk lower bound](../gauss_zeckendorf_sevenfold_20261129/MARKED-TARGETS.md) · [Pollock, Hadwiger–Nelson and AMM closing bits](../hadwiger_pollock_closing_bits_20261129/README.md)

For a hypothetical diameter-two, degree-57 Moore graph the pentagons through one root form a binary cycle basis. Their sheet-return labels determine the labels on all Ihara prime cycles. A nontrivial involution belongs naturally on a double cover; Ishida's theorem rules out an involution of the base. If every pentagon through the root exchanges sheets, the cover is the canonical parity cover. The smallest positive number of base pentagons that return on their own sheet after an allowed change of signing is **3,136**, out of 58,094,400. Degree-57 existence remains open. [Proof, next weights and graph-RH obstruction](MOORE.md) · [Ishida's no-involution theorem](https://arxiv.org/abs/2606.29183v2)

There is an explicit transfer to any such signed graph. Label each undirected edge by a different good prime $p_e$. Its positive twist character $(p_e/3)(p_e/19)$ can realize either prescribed sheet sign, even after specifying which $4k\pm1$ list supplies that edge. The nine classes per sign triple and Dirichlet's theorem supply distinct choices for every edge. The root-sign ratio of the positive twist by the squarefree product of the edge labels on a walk is its sheet character, by the coprime twist formula. Thus the pentagon weight bounds transfer to **these assigned prime labels**. The Moore parameters alone do not select prime labels. On the actual Collatz core the labels are the visited primes themselves and the relation $v=a+b$ restricts the choices.

For quadratic dynamics the same two local symbols act on actual marks. For $f_p(x)=x^2-(p+3)/4$ the period-two orbit has points $(-1\pm\sqrt p)/2$ exchanged by iteration. Their local splitting at 3 and 19 gives precisely the two bits on good primes. Over $\mathbb Q$, across both prime lists this family has only the finite rational periodic points $-1,2$ at $p=5$, both fixed. The general rational-period question usually called Poonen's or the Poonen–Morton conjecture extends far beyond this family. Manin–Drinfeld concerns torsion of degree-zero cusp divisors; on $X_0(57)$ the three sign divisors here have orders $5,3,3$, and the simultaneous-minus order-three class reads the product character. Neither torsion of an orbit difference nor stability of an unordered quadratic orbit forces its marked points to be rational. [Dynatomic, Manin–Drinfeld and twist calculations](ARITHMETIC.md)

**FINITE-EXACT.** From this directory run the four Python checkers. The independent prime replay uses the standard library; the optional root-number verifications require PARI/GP. [Prime graph and period cutoff](prime_edges.py) · [Moore covers](moore.py) · [Arithmetic and cusp checks](arithmetic.py) · [Return words, literal tournament reflections and Fricke directions](returns.py)
