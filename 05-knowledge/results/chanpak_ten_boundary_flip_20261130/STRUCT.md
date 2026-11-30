# Why the coefficient at four fails, and what two synchronized blocks change

## The one-block obstruction has a path interpretation

**PROVED.** Let a finite tournament have a marked vertex $x$ that is replaced by a transitive block of positive width $w$. Write its height as $H(w)=\sum c_j j^w$. Put $L=N^+(x)$ and $U=N^-(x)$. The [marked visit matching theorem](../chanpak_matching_folds_branching_20261122/EULER-GLUING.md) identifies its largest base as $1+\nu$, where $\nu$ is the maximum matching size among the arcs $L\to U$. The [rooted cycle packing formula](../chanpak_square25_dilation_20261123/EXTENSIONS.md) shows why the coefficient there is divisible by $\nu!$.

One can see this directly in an exterior word witnessing the top base. Unfilled seams from $U$ to $L$ can always be bridged by the block. Thus such a word has an initial string in $U$, a list of $\nu$ nonempty chunks of the form $L^+U^+$, and a final string in $L$. The $L\to U$ arc in each chunk is compulsory. The chunks have disjoint vertex labels. Their order may be permuted arbitrarily and uniquely recovered. Each word contributes one to the leading coefficient, making the $\nu!$ factor literal.

In particular a target of the form
\[
  F_s(w)=2s^2 4^w-s2^w+\epsilon,\qquad \epsilon\in\{-1,1\},\quad s=2^u,\ u\ge0
\]
has required top matching size three and leading coefficient $2s^2$, prime to three. It cannot be realized as a whole profile at any exterior order. At ten exterior vertices, an individual $E_{61}+\epsilon$ hit would force exactly this profile by [the coefficient-box theorem](../artin_zeckendorf_aliquot_level11_20261130/GATE_WIDE.md). Both individual endpoints are therefore impossible.

Physical realizability can fail after three successful samples. For the first three to agree, the first three visit-word counts in the Stirling expansion must be
\[
  8s^2-2s+\epsilon,\qquad 12s^2-s,\qquad 8s^2.
\]
The first and last of these are coprime. All components before and after the rooted strong component multiply every visit count by the same odd number, so they must be transitive singletons. See [strong-fibre reduction](../chanpak_construction_survey_20261130/FIBER.md). For $s=1,2,4$ the first sample is at most 121, below Busch's minimum of 225 for strong orders from eleven onward. Thus the strong core has at most ten vertices and can be padded to ten by transitive singletons without changing any sample. The completed order-ten census in the coefficient-box theorem rules out even the three-sample prefix in either sign at these scales, at *any* exterior order. For larger scales an abstract prefix alone does not determine its fourth sample. In the Stirling representation the fourth difference $H(4)-6H(3)+11H(2)-6H(1)$ is 24 times the four-visit count, a multiple of $24\cdot6$. Substitution of $F_s$ gives $48s^2$. Conditional on the first three matches the fourth physical height minus the required one is $96\pmod{144}$.

## Two growing ports have an exact growth test

**PROVED.** Let $X\to Y$ be two marked sites of a fixed strongly connected tournament quotient. Replace them by transitive blocks of widths $p+u,p+v$, where $u,v$ are fixed integers and $p$ is large. A run word has $r$ copies of $X$ and $s$ copies of $Y$ and uses every ordinary site once. Its contribution is
\[
  r!\,\left\{ {p+u\atop r}\right\}
  s!\,\left\{ {p+v\atop s}\right\}.
\]
A gap between ordinary vertices can include each port at most once, since $X\to Y$. The synchronized growth base is therefore exactly the maximum attainable product $rs$. For fixed offsets the leading terms from all words at that product have positive coefficients.

For either port $Z$, call an ordinary site a guard if it lies on every directed triangle through $Z$. Then the synchronized growth base is at most four **if and only if each port has an ordinary guard**. The two guards may coincide. The sufficiency was used by the earlier [two-port search](../chanpak_cech_perfect_seams_20261122/NORM-AND-PORTS.md). Necessity makes it an exact structural reduction for strong quotients.

Indeed each return from $Z$ to $Z$ uses some arc from $N^+(Z)$ to $N^-(Z)$, and hence uses its guard. Thus neither port can occur three times in a run word. For the converse suppose $X$ has no ordinary guard. Project each of its return edges $a\to b$, $a\in N^+(X), b\in N^-(X)$, to its ordinary endpoints, omitting $Y$. This gives edges of a bipartite graph and possibly singletons. Each set is nonempty. Pairwise-intersecting sets in a family of this form have a common vertex: a singleton forces its vertex, and three pairwise-intersecting two-element sets without a common vertex would make a triangle in a bipartite graph. There are therefore two return edges with disjoint ordinary supports.

If either return uses $Y$, run the two triangles successively from $X$ and append $Y$. This already gives three occurrences of $X$ and at least two of $Y$. Otherwise there is an ordinary matching of size two in the return graph. Choose a shortest path from $Y$ to any vertex in $N^-(X)$, which exists by strong connectivity. Before the final vertex all its vertices lie in $N^+(X)$, and before its penultimate vertex $a$ none has an edge into $N^-(X)$. Indeed such an edge would shorten the path; the path need never go through $X$ since any arc entering $X$ starts in $N^-(X)$. There is a size-two matching containing $a$, since any matching of size two can be modified at an edge incident to this nonisolated vertex (or augmented if both endpoints are free). Use the path prefix $Y,\ldots,a$, take its matched edge to $b$, and return to $X$. The other matched return remains wholly unused. We obtain
\[
 X,Y,\ldots,a,b,X,a',b',X,Y .
\]
If $a=Y$, use $X,Y,b,X,a',b',X,Y$. Each ordinary site occurs at most once. Inserting every omitted ordinary site by the tournament path insertion rule preserves both port multiplicities. This gives growth at least six. Reversing the tournament interchanges the port roles and proves necessity for $Y$ as well.

Removing the two guards makes $X,Y$ singleton strong components. With their guards absent no triangle traverses either port, and an oriented cut $N^-(Z)\to N^+(Z)$ separates its incoming and outgoing sides. The residual quotient therefore consists of three ordered subtournaments separated by $X,Y$. They may be empty. A fourfold growth rate in the strong case permits only the bilinear profile
\[
        h(i,j)=C+a2^i+b2^j+D2^{i+j},\qquad D>0.
\]
It gets the base four by two independently repeatable visits. This bypasses the one-port factorial obstruction.

## Exact unrestricted-offset test

For the upper or lower endpoint $E_p+\epsilon=2^{2p-1}-2^{p-1}+\epsilon$, the constant must be $C=\epsilon$. Put $z=2^{u-v}$. Eliminating the common shift from the quadratic and linear coefficients gives
\[
                  Dz=2(az+b)^2 .
\]
The quantity $-(az+b)$ must be a positive integral power of two or its reciprocal (including one). This condition and the positive dyadic-power root are sufficient: if $-(az+b)=2^t$, use $v=-1-t$, $u=v+\log_2z$. If $a=b=0$ the linear coefficient cannot match. Otherwise the polynomial is nonzero because $D>0$, and its rational roots can be enumerated by the quadratic formula. The test covers all integer width offsets without imposing any offset range.

On every strong quotient we also have $D>0$ whenever both ports have guards. Take a directed path from $Y$ to $X$ with no repeated sites, surround it as $X,Y,\ldots,X,Y$, and insert the omitted ordinary sites. This realizes $(2,2)$. Thus all the prefiltered strong profiles have exactly the stated form.

## The two-port census

**FINITE-EXACT, with all-offset consequences.** In every strong quotient through order ten, for every choice of two distinguished vertices and every pair of integral offsets, neither individual profile equals $E_p-1$ or $E_p+1$ for all sufficiently large $p$. The integer roots above rule out equality even on an infinite unbounded subsequence: a nonzero finite sum of distinct real positive exponentials has eventual fixed sign, by its largest nonzero term. Strong quotients with growth greater than four have the same immediate asymptotic obstruction.

| Quotient order | Strong classes | Unordered marked pairs in the class representatives | Exact guard test passes | Distinct profiles with constant $\pm1$ |
|---:|---:|---:|---:|---:|
| 3 | 1 | 3 | 3 | 0 |
| 4 | 1 | 6 | 5 | 1 |
| 5 | 6 | 60 | 22 | 6 |
| 6 | 35 | 525 | 105 | 27 |
| 7 | 353 | 7,413 | 573 | 112 |
| 8 | 6,008 | 168,224 | 4,026 | 534 |
| 9 | 178,133 | 6,412,788 | 41,994 | 2,791 |
| 10 | 9,355,949 | 421,017,705 | 743,104 | 16,505 |

Pairs use increasing labels within each canonical representative. Both orders of the numerical offsets are available. The order-two quotient is transitive and never has the required growth.

For the *upper* endpoint, this all-offset exclusion also covers nonstrong quotients of order at most ten. Outside components containing neither port, the ordinary height is a fixed odd multiplier which must divide the constant term $+1$. If both ports lie in one strong component, discard that multiplier and apply the table. If the ports are in different components, each component's growth base is an integer by the one-port matching theorem. Their product must be four. When one component has growth one, its expansion has only a constant term, which divides one; the other component is subject to the one-port obstruction. Otherwise the two components both have growth two, giving a product of two nonconstant rational linear polynomials in $2^p$. This contradicts the irreducibility over $\mathbb Q$ of $2T^2-T+1$ with $T=2^{p-1}$. See [the two-port norm obstruction](../chanpak_cech_perfect_seams_20261122/NORM-AND-PORTS.md). In particular no such quotient admits the requested persistent boundary-arc crossing.

The code also examines an isolated $E_{61}$ target within the strong guard-passing class without requiring the widths $i,j$ to have a prescribed relation. For $i,j\ge2$, at least one two-by-two run word exists, so $H(i,j)\ge(2^i-2)(2^j-2)$. It suffices to test $2\le i\le121$ and solve the linear equation in $2^j$ exactly. Its slope $D2^i+b$ is positive: the mixed run contributes at least one strictly increasing term and the other run counts are nonnegative. A singleton width leaves a single transitive module with at most nine exterior vertices, already excluded by the earlier census. This check found **zero isolated hits of either sign** through strong quotient order ten. At order ten it tests all 545,026 distinct bilinear profiles, including constants other than $\pm1$. To speed the division, the smaller of $i,j$ is bounded also by the 2-adic valuation of $E_{61}+\epsilon-C$. Either orientation of the smaller width is tried. The isolated search covers only guard-passing quotients. A faster-growing template might equal the target once.

For reproduction, in this directory compile the reader and pipe the default nauty upper-triangle stream into the exact offset solver. Substitute each order from 3 through 10 for 10. The optional second argument `literal` on the C++ reader disables the guard prefilter and uses only the run enumeration; this gives the same profile multiplicities at order eight. The C++ reader discards a partial word with a port product exceeding four because ordinary vertices can always be inserted into it. If the other port is still absent it can be inserted by the same rule before completing the ordinary vertices. The Python solver includes an algebraic positive control having both the exact persistent profile and an isolated hit at widths $(60,60)$.

```sh
c++ -std=c++17 -O3 STRUCT-two.cpp -o /tmp/chanpak-two-ports
gentourng -qc 10 | /tmp/chanpak-two-ports 10 | python3 -B STRUCT-offsets.py
```
