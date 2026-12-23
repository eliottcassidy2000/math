# Arithmetic from tournament edits. A hidden triangle and a sevenfold successor

**PROVED** in sections 1, 3–5, with the explicit small enumerations marked **FINITE-EXACT**. Section 2 uses a **FINITE-EXACT** minimization over all labelled five-vertex tournaments. [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains **OPEN**.

The useful operation here is to hold two new vertices fixed except for their mutual arc. In a tournament containing a homogeneous directed triangle, a single newcomer cannot tell which way that triangle runs. Two newcomers can convert its orientation into **twice the ordinary path count of the contracted board**. There is an explicit family of successor pairs where this invisible orientation controls a sevenfold count in every 7-adic precision.

## 1. Counts as natural numbers and a choice of operations

Write $H(T)$ for the number of directed Hamilton paths. Work in
$$
 \mathcal A=\{(H(T)-23)/2:H(T)\ge23\}.
$$
The claim $\mathcal A=\mathbb N_0$ is equivalent to the conjecture, using [THM-1370, the exclusions](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) and [the small witnesses](chan-pak-bounded-flips-for-integer-differences.md). By the [minimal multiplicative generators](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md), the outstanding unbounded tests are exact attainment of $p$ and $7p$ for primes $p>3$, $p\ne7$. Different witnesses are allowed.

* Concatenating boards with every cross arc forward multiplies $H$. In the new coordinates the result is $253+23(a+b)+2ab$. Repetition implements powers. A vertex inserted as a source or sink costs nothing in the count. Arbitrary induced growth has a [large minimum positive gain](../05-knowledge/results/session214_chan_pak_combined_proof_20261107/forced-shuffle/PROOF.md), so adding a vertex or pair alone cannot implement successor above 23.
* Removing and replacing a vertex allows its contact set to be changed. The response to **all** replacements is a quadratic. It predicts the result of any number of flips incident with that vertex while the old board stays fixed. It need not predict what happens at a second marked site.
* Taking a signed difference is a stronger arithmetic permission. [Bounded flips](chan-pak-bounded-flips-for-integer-differences.md) realize **every** natural number as a half-difference. The challenge is to obtain a single prescribed ordinary count. Below we retain the two absolute readings through the calculation.

There are two distinct uses of $f,g$. [Binary absorption and radix carry](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) record which input dominates and which quotient is discarded. The unary figurate rules select the odd member $f(n)$ of $n,n+1$ and halve the even member to get $g(n)$. Then
$$
 f(n)g(n)=T_n=n+\binom n2,\qquad T_{a+b}=T_a+T_b+ab.
$$
This common simplex and polygonal sequence counts the independent coordinates of the quadratic response. Adding one name creates $n+1$ new coordinates, adding two creates $2n+3$, and the $ab$ cross pairs admit $2^{ab}$ orientations. Here addition, multiplication and powers count different things. The [Berggren calculation](chan-pak-berggren-children-and-five-chords.md) keeps the discarded half-bit and turns $T_mT_n$ into a three-child recursion with one product correction.

For cost comparisons, $a^b>b^a$ compares $\log(a)/a$ with $\log(b)/b$. Decrease of the latter function past $e$ gives $e^\pi>\pi^e$. The [triangle versus four-vertex comparison](chan-pak-bounded-flips-for-integer-differences.md) explains why the denominator matters. Although $3^5>5^3$, at twelve **vertices** the directed triangles give $3^4<5^3$ from strong fours. Section 4 uses two different bases on exactly the same number of host vertices.

## 2. Fifteen square-sum sites, seven consecutive readings, six free choices

On five old labels, measure $F(S)=(H(T+v_S)-1)/2$ where the newcomer beats exactly $S$. Use the [square-sum walk](chan-pak-figurate-operations-and-moore-transition.md). The graph on $1,\ldots,15$ with square sums has forced endpoints 8 and 9. These are labels, independent of the values of $H$.

    label      8  1 15 10   6  3 13 12   4  5  11 14   2  7   9
    mask       1  3  7  6  14 10 11  9  13 12  28 24  26 18  19
    weight    28  1 -10 9 -19  9  9 -19 -10 29 -20 19 -19 19 -20

The [triangular lattice theorem](chan-pak-triangular-lattice.md) gives an integral check on these labels. Dot the last row with the fifteen $F$ readings and add 15. The result is **six times the number of directed Hamilton pentagons on the old board**. Indeed in the evaluation matrix with columns $1,x_i,x_i x_j$ and the final endpoint constraint, apply $6$ times row zero of the inverse minus the next five rows. This reads $6p-W$ in that theorem's notation. The two forced endpoints have identical weights modulo six, both 4. The interior label 1 has weight 1, so its reading modulo six follows from the other fourteen.

**FINITE-EXACT.** For the actual physical responses the following stronger compression holds, using fixed nonadaptive tests.

* All $2^{10}$ old orientations give exactly **932** distinct functions on the 32 masks. To identify the function, six arbitrary tests are necessary and sufficient. One choice is $3,5,10,13,19,20$.
* If each next test must flip one arc, seven readings are necessary and sufficient among **all** walks. Along the displayed walk exactly one consecutive seven-test segment works. It has labels $13,12,4,5,11,14,2$, entirely between the forced endpoints.
* There are 840 singleton response classes and 92 doubletons. Of the latter, 80 differ exactly by reversal of a homogeneous triangle and 12 by reversal of the whole regular five-vertex tournament. A suitable second newcomer distinguishes each pair.

The [replay](../04-computation/experiments/chan_pak_natural_count_actions.py) calculates all responses by the integer contact formula, then makes a bitset of unresolved pairs for each test. Separation is empty intersection. By relabelling and taking the converse (complementing every mask), the first test can be $0,1,3$. Try every other four choices and every five-step bit walk, including repeats, to certify the lower bounds. The seven readings need a lookup in a finite set. The original fifteen still give linear interpolation on the whole ambient lattice.

The two middle levels project from pairs and complementary triples to disjoint pairs on five symbols. A cyclic order on the symbols selects two degree-two pentagons. Connecting them by disjointness gives the cubic Petersen graph. This is the [Moore transition](chan-pak-figurate-operations-and-moore-transition.md) behind the walk. Independently the three Pythagorean child bits select five strong chord masks. Their [branch group and first automorphism group](chan-pak-berggren-children-and-five-chords.md) have orders $32,384$ and are solvable by explicit extensions. The ambient $S_5$ action with simple factor $A_5$ belongs to the five freely permutable symbols. A classification theorem for finite simple groups is unnecessary here. The branch labels themselves obstruct that full action.

## 3. How two marked sites recover a contracted count

Call a subset a module when each outside vertex beats all of it or loses to all of it. Let $T$ be any tournament with a distinguished vertex $v$. Substitute a directed triangle $i\to j\to k\to i$ for $v$, retaining external comparisons, to obtain $R$.

**Invisibility.** Reverse all three triangle arcs while keeping all other comparisons, including those to an arbitrary single newcomer. The count is unchanged. Among the triangle vertices two have identical comparisons with that newcomer. Transposing those two is an isomorphism to the reversed board. The same argument with several newcomers gives a necessary condition for any fixed menu of experiments to distinguish all hidden triangle reversals. For each triple some experiment must assign its three names distinct vectors of comparisons with the newcomers. Experiments with two newcomers thus need a family of four-colorings separating every triple.

**Two-site identity.** Add $a,b$ beating only $i,j$ respectively among the old vertices. Write $h_{ab}$ when $a\to b$ and $h_{ba}$ after reversing that arc. Then
$$\boxed{h_{ba}-h_{ab}=2H(T).}$$
Reversing the triangle itself exchanges the two readings by interchanging $i,j$ and $a,b$. Thus one fixed two-newcomer experiment detects its orientation.

To prove the identity, let $C_{ij}$ count ordered pairs of nonempty paths covering $R$, the first ending at $i$, the second starting at $j$. Paths with $a,b$ separated cancel in the difference. For an adjacent block $ab$ the old part before it must avoid ending at $i$, the part after it must be empty or start at $j$. Its number is
$$H(R)-e_i+L_j-C_{ij},$$
where $e_i$ counts spanning paths ending at $i$ and $L_j$ counts such ordered splits with second path starting at $j$ and first possibly empty. Exchange $i,j$ for the block $ba$. Triangle rotation gives equal $e$ and equal $L$. Hence $h_{ba}-h_{ab}=C_{ij}-C_{ji}$. This last difference is exactly the decrease in $H(R)$ when the old arc $i\to j$ is reversed, by cutting the paths that use the changed arc.

That old reversal turns the module transitive. In a spanning path group the vertices of the module into maximal consecutive runs. With two or three runs both triangle types have six ordered path partitions. With one run their counts are three and one, and the possible positions and outside orders are exactly the paths of $T$. This proves the identity, including the one-vertex $T$.

The two-site difference also has a useful general version. On an arbitrary old board let $D(A,B)$ be the count with $a\to b$ minus the one with $b\to a$, when their old win sets are $A,B$. Then
$$
 D(\{i\},\{j\})-D(\{i\},\varnothing)-D(\varnothing,\{j\})+D(\varnothing,\varnothing)
 =C_{ji}-C_{ij}.
$$
Only the two exclusions in the adjacent-block count contribute a mixed term. Since the single-site weights give $2w_{ij}=C_{ij}+C_{ji}$, these two experiments recover the **ordered** cuts. With the old arc orientation retained this determines its exact flip gain even away from modules. The single-site projection lost precisely the skew part of these two cut counts.

## 4. Absolute counts and the sevenfold split

Take $T$ to be a source followed by any nonempty tournament $E$, and replace that source by the triangle. Let $K_s(E)$ count ordered partitions into $s$ directed paths with empty parts allowed. Then the absolute readings satisfy
$$
 \boxed{h_{ab},h_{ba}=4K_3(E)+9K_2(E)\ \mp H(E)}
$$
in increasing order. Both boards are strong. The triangle beats $E$, which beats both marks, each returning to the triangle.

For the finite coefficients compress maximal runs of $E$ to identical tokens. A token can only be followed by $a,b$ or the end, so at most three occur. With one, two, three tokens the numbers of admissible skeletons are respectively $(29,21,4)$ for $ab$ and $(31,21,4)$ for $ba$. The checker simply permutes these tokens and the five marked vertices, rejecting illegal adjacencies. Multiply by the ordered **nonempty** partition counts $H,K_2-2H,K_3-3K_2+3H$. The displayed formula follows. With empty $E$ the zero-token readings are $11,13$ instead.

In particular for a transitive $E$ of size $n\ge1$ each vertex independently chooses its path slot, so put
$$M_n=4\cdot3^n+9\cdot2^n,\qquad h_{ab}=M_n-1,\quad h_{ba}=M_n+1.$$
This is a literal successor in $\mathcal A$ at every width. Its first three values of $n$ giving a sevenfold upper count have the following factorizations by trial division.

| $n$ | lower prime | upper count |
|---:|---:|---:|
| 4 | 467 | $7\cdot67$ |
| 6 | 3491 | $7\cdot499$ |
| 10 | 245411 | $7\cdot35059$ |

All three prime cofactors also occur as ordinary counts. Here are explicit independent boards using the [binary tail convention](chan-pak-berggren-children-and-five-chords.md). Use outgoing bit masks, starting at bit zero. Prepend a transitive chain beating the core, then add a newcomer beating the indicated core set and winning against the chain at the ones of the binary word, most significant bit first. The verifier computes the full path counts directly.

| cofactor | core masks | core count | win mask on core | word |
|---:|---|---:|---:|---|
| 67 | 6,12,8,1 | 5 | 4 | 11 |
| 499 | 2,4,1 | 3 | 1 | 1000101 |
| 35059 | 6,60,56,49,33,1 | 23 | 28 | 11110111 |

These witnesses exhibit both prime lanes for the three specified cofactors. The table alone gives no rule to divide a general Hamilton count by seven.

**PROVED.** The lower count never vanishes modulo seven. The upper count does exactly for $n\equiv0,4\bmod6$.

* At $n=6m>0$ the quotient $(M_n+1)/7$ is always $2\bmod7$.
* At $n=4+6m$, for every $k\ge1$, the map
$$m\longmapsto (M_{4+6m}+1)/7\bmod 7^k$$
is a permutation of the residues modulo $7^k$. Each specified cofactor has a unique next base-seven digit of the exponent parameter at every lift.

Indeed $t=3^n$ visits the six units modulo seven and $2^n=t^2$ there. The upper equation is $2t^2+4t+1=0$ with roots $1,4$. The lower equation has nonsquare discriminant $24\bmod7$. Since $3^6=1+7\cdot104$ and $2^6=1+7\cdot9$, changing $n$ by $6d7^j$ changes $M_n$ modulo $7^{j+2}$ by
$$
 d7^{j+1}\big(4\cdot3^n\cdot104+9\cdot2^n\cdot9\big)
 \equiv d7^{j+1}\cdot4(2^n-3^n)\pmod{7^{j+2}} .
$$
Use the binomial theorem for $j\ge0$. The coefficient vanishes on the first class, yielding the constant $M_0+1=14$ modulo 49. On the second class it is 6 modulo seven. This proves the digit rule by induction from the trivial modulus. Both field roots were simple. The different behavior comes from the integer update of the **two** powers, whose relation $3^2=2\bmod7$ already fails modulo 49.

There is also no finite list of primes that blocks joint primality of $M_n-1,(M_n+1)/7$ throughout the first class. Take positive $n$ divisible by six and by $p-1$ for every prime on the list above seven, and also by four to handle five. Then the undivided counts at these primes reduce to $12,14$. Both counts are odd and units modulo three, and the seven calculation handles the quotient. This leaves arbitrarily large eligible widths for every fixed list. It gives neither simultaneous primality nor control of the archimedean target.

## 5. Which edits change topology?

Fix a directed Hamilton path as a spine. Start with the transitive order on that spine and reverse exactly the desired backward chords, in any order. Give chord $j\to i$, $i<j$, the interval of cuts $[i,j-1]$. Its endpoints and everything between are strongly connected by the spine. A cut covered by no chord has all comparisons pointing forward. Consequently the surviving boundaries of the strongly connected components are **exactly the uncovered cuts** after every step.

The topology of unions of components goes from discrete to indiscrete precisely when the last cut disappears. Forward reachability alone gives a chain of opens as explained in [the two geometries](tournament_metagraph_reachability_two_geometries_20261213.md). In the partition topology the **fewest strict coarsenings**, over all orders of these flips, equals the minimum number of chord intervals covering their union. The strict steps must cover it and a minimum cover can be placed first. Each of its members has a private cut. The **most strict coarsenings** equals the largest size of a subfamily in which every nonempty subfamily has some interval with a private cut. Take the last strict step within a subfamily for necessity. For sufficiency repeatedly remove one such interval and then insert in reverse removal order. These statements optimize within the chosen spine and chord set.

This separates two ways of searching for a count. For a strict coarsening $h\to h'$ with $h'=7p$ the [sevenfold topology theorem](chan-pak-sevenfold-topology.md) forces $2h'-3h\ge11$, sharply. For either prime lane a bounded value of that defect reaches only $O_C(\log X)$ targets through $X$. Section 4 keeps the topology fixed and achieves gain two. In both settings the ordinary count remains essential. The partition forgets every orientation inside a strong component.

## 6. A two-leg model and the next exact-placement test

**PROVED, finite-field model.** The three coordinates in section 4 give an explicit elementary example of the [vector-bundle modification description of shtukas](https://math.berkeley.edu/~fengt/FFL.pdf#page=29). Use the trivial rank-three bundle on the projective line over $\mathbb F_7$ and base $\operatorname{Spec}\mathbb F_7$. The base Frobenius acts identically. Away from the legs $0,1$ use the rational isomorphism to the base Frobenius pullback
$$
 \tau(z)=\operatorname{diag}(w,w^2,1),\qquad w=z/(z-1).
$$
The orders at the two legs are $(1,2,0)$ and $(-1,-2,0)$, with no other modifications. This uses the convention allowing general modification types. On the fiber $z=3/2$ the matrix is $\operatorname{diag}(3,2,1)$. Iterating on $(1,1,1)$ gives the three slot counts for a transitive host modulo seven. The two row functionals are $(4,9,\pm1)$. This models the transfer with a chosen coordinate and chosen legs. The names of the newcomers do not canonically define points on a curve.

All three linear coordinates are necessary even for one absolute sequence over $\mathbb F_7$. The Hankel matrix of $M_{n+r+s}+1$, $0\le r,s\le2$, factors into the Vandermonde on $3,2,1$, the diagonal of $4\cdot3^n,9\cdot2^n,1$, and the transposed Vandermonde. Its rank is three. Any time-independent linear state realization with linear output factors this matrix through its state space. Taking the difference of the two absolute readings leaves only the constant coordinate on transitive hosts. The arithmetic lift in section 4 uses the integer slot counts, extra data absent from the fiber over seven.

**OPEN.** The scalar problem is to place an absolute reading at the requested integer. The transitive family is exponentially sparse. A different way to retain more choices is the [two-chart Zeckendorf construction](chan-pak-zeckendorf-two-charts.md). Its determinant $-1$ retains the address and inversion cost, while insisting on no adjacent ones first obstructs joint residues at 16. Appending one digit on the auxiliary boards repairs the separate obstruction at three for the eight [tree states](chan-pak-berggren-children-and-five-chords.md). The [twelve simultaneous counts](chan-pak-twelve-count-sieve.md) admit power-sized small-prime exclusions near every large target. Adding the [matched three-to-five prefixes](chan-pak-binary-collapse-of-triangle-blocks.md) extends the simultaneous sieve to [fifteen readings with a common deletion parent](chan-pak-twelve-count-sieve.md#5-fifteen-simultaneous-counts-with-a-common-deletion-parent). These results control addresses, intervals and local tests.

A concrete test for the two-site approach is to vary $E$ while retaining a prescribed $H(E)$. For example, at fixed $H(E)=3$ it consists of one cyclic triangle and singleton components. Then $K_s$ multiplies across the ordered components and is independent of where the triangle sits. More generally at any bounded $H(E)$ there are only boundedly many nonsingleton component lists, by the [component bounds](chan-pak-sevenfold-topology.md). Placing a total of $r$ singletons anywhere just multiplies $K_2,K_3$ by $2^r,3^r$. Thus even with all placements and arbitrary bounded half-gaps the family of section 4 supplies only $O_C(\log X)$ heights up to $X$ when $H(E)\le C$. To get more values with this construction the half-gap must grow, or the two marked vertices must interact nonuniformly with the host. The latter keeps the ordered cut formula of section 3 available.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_natural_count_actions.py` for the complete five-name minimization, terminal weights, hidden pairs, run coefficients and three prime examples. It also evaluates every residue in the two exponent classes through cofactor modulus $7^5$. The all-precision argument is the binomial proof above.
