# Two nonuniform contacts and a six-digit Moore shell

**December 1, 2026.** Exact results and finite tests continuing the [tandem session](../chanpak_moore_tandem_shell_transfer_20261201/README.md). The Moore partial graph is not a degree-57 Moore graph; the tournament construction is not an inverse for arbitrary prime $p$.

## 1. Preserve the whole tournament, add two contacts, multiply by seven

The [previous pair](../chanpak_prime_seven_torus_20261201/README.md) can in fact be nested. Label the upper tournament $0,\ldots,6$, with all arcs forward in this order except
$$2\to0,\quad3\to1,\quad4\to0,\quad4\to2,\quad6\to0,\quad6\to1.$$
Keep vertices $0,1,4,5,6$, mark 5, and regard 2 and 3 as the two contacts to be added. Vertex 2 points to $0,5,6$ but receives from $1,4$; vertex 3 points to $1,4,5,6$ but receives from 0. These are genuine nonuniform contacts. In all four states the only outneighbor of the mark is 6. The original tournament remains induced, including when any tournament $U$ is substituted for the mark.

Write $h=H(U)$ and $f=F_2(U)$, the number of two **ordered** path slots (possibly empty) covering $U$. The signature is:
 
| Added vertices | Count | Singleton filling | Two-site transitive filling |
|---|---:|---:|---:|
| None | $h+6f$ | 13 | 25 |
| 2 only | $h+12f$ | 25 | 49 |
| 3 only | $3h+13f$ | 29 | 55 |
| 2 and 3, $2\to3$ | $7h+42f$ | 91 | 175 |
| 2 and 3, $3\to2$ | $7h+33f$ | 73 | 139 |

The two finite columns prove each full identity. Every Hamiltonian path uses at most two runs in $U$, since every nonfinal run exits to the same vertex 6. The ring of readouts is linear on $(H(U),P_2(U))$, where $P_2=F_2-2H$ counts two nonempty ordered paths. For the two calibrating fillings those coordinate vectors are $(1,0),(1,2)$, so they distinguish all such readouts. The replay gives the two finite columns by endpoint dynamic programming.

Thus the ratio 1:7 holds while retaining the original tournament unchanged. A one-contact deletion exposes a hidden coordinate: twice the no-contact height minus the 2-only height recovers $h$; the difference of those heights is $6f$. Reversing the *mutual* arc of the contacts changes the height by exactly $9f$. This is why adding the two contacts is not the sum of the two one-contact responses. Filling by a chain of $m$ sites recovers the earlier family $6\cdot2^m+1$ and its sevenfold companion, now as a literal induced extension. Arbitrary filling also gives the previous prime pairs with this stronger embedding property.

This does not contradict the [homogeneous module obstruction](../chanpak_moore_tandem_shell_transfer_20261201/CHAN-PAK.md): the payload stays homogeneous at site 5, but the entire lower witness is not a homogeneous module in the upper one.

### One new vertex can hit individual targets

For a tournament $T$ and a new site $x$, write $b_i=1$ if $i\to x$. Let $e_i,f_j$ count spanning paths of $T$ ending at $i$ and starting at $j$, respectively. Let $D_{ij}$ count ordered two-path covers with the first path ending at $i$ and the second starting at $j$. Then
$$H(T+x)=\sum_i e_i b_i+\sum_j f_j(1-b_j)+\sum_{i,j}D_{ij}b_i(1-b_j).$$
This is exact: remove $x$ and classify it as last, first or interior. The table $D$ is a subset convolution of endpoint counts. This gives every contact mask without recounting the enlarged tournament.

The census of fixed-path boards of input order at most seven yields the following prime targets with a one-vertex induced extension of height $7p$:
$$5,13,19,29,31,37,41,47,53,59,71.$$
For example on the seven-vertex fixed-path mask 365, contact mask 99 gives $71\to497$. The published bank defines the mask conventions and replays every witness. The exhaustive check also finds no one-contact **synchronized** ratio-seven pair in this order window with one marked vertex that still has just one in- or outneighbor and has a nonzero two-run coefficient. This is a finite comparison, not a general one-contact obstruction. Ordered joins transport each individual extension to arbitrary realizable factors without changing the direction of the new contact with the old component.

## 2. Six natural numbers generate an actual 550-site partial graph

Use labels $0,\ldots,9$ for the lexicographically ordered two-subsets of $\{0,\ldots,4\}$. Disjoint subsets give the Petersen edges; intersecting subsets give the complement edges where shell matchings are required. At each Petersen vertex place a fibre of 54 sites, indexed by $\mathbb Z/54$. A complement edge $i\to j$ uses the shell matching $x\mapsto x+g_{ij}$, with opposite shift in the reverse direction.

Rotate all underlying symbols by 1 modulo 5. The 30 complement edges come from six orbits of edges; use oriented representatives
$$ (0,1),\ (0,2),\ (0,3),\ (0,5),\ (0,6),\ (1,2). $$
Starting from these orientations, rotation carries the same gain with it. The six gains
$$ (36,37,0,10,9,0)\pmod{54} $$
give a legal shell. The replay constructs the entire graph: a Petersen, 54 neighbors at each of its ten sites, and 30 inter-fibre matchings. The result has **550 vertices, 2,175 edges, no triangles or squares**. The ten Petersen sites are already degree 57. Every other site has degree 7, with exactly 50 contacts still needed. The same construction modulo 18 uses the list $(0,1,0,10,9,0)$ and gives the projected matchings for an order-three chart.

For any pair of distinct fibres $u,v$, four old routes are available (direct if adjacent in the complement, plus the routes through common complement neighbors). Their shift list $D_{uv}$ must have four distinct entries. That suffices for girth in the shell: same-fibre two-step collisions cannot occur because each inter-fibre relation is a matching. The existing Petersen edges and its attachments create no new collision: each pair of Petersen sites already has its unique internal short route, shell edges only connect fibres of nonadjacent Petersen sites, and any shell site has just one fixed neighbor. The replay also verifies the no-collision criterion on all unordered pairs directly. In particular the previous [$K_4$ phase filter](../chanpak_moore_tandem_shell_transfer_20261201/MOORE.md) is automatic for the lifted shell. This is a compressed witness for the *partial* graph, not a speculative drawing.

## 3. What a compatible list of remote contacts must do

Try supplying the missing incidences by 50 length-ten words $w^a$. With fibre modulus 54, develop each word by all 54 simultaneous translations, yielding 2,700 remote addresses. Coordinate $i$ gives the one contact in fibre $i$. For each column pair $(u,v)$ the 50 differences $w_v^a-w_u^a$ must give each residue **outside** $D_{uv}$ exactly once and each in $D_{uv}$ zero times. This is a simultaneous requirement across 45 pairs, not 45 independent completions. For the modulus-18 quotient there are 50 base words developed 18 ways, giving 900 orbit addresses. Its required multiset is three copies of each residue with the four elements of $D_{uv}$ removed. Both are exact reformulations for this extra development ansatz. Neither imposes translation symmetry on the still-unknown remote graph itself.

Taking first moments, set $\beta_i=\sum_a w_i^a$. Since the undeleted tally has 54 values before removing the four, the moment constraints are
$$\beta_v-\beta_u\equiv m/2-\sum D_{uv}\pmod m,\qquad m=18\ \text{or}\ 54.$$
They reduce to triangle sums of the right side. The displayed chart passes all 45 equations at both moduli. There are exactly nine lifts of its six digits from mod 18 to mod 54 that pass route distinctness and the moment equations, out of $3^6$. Normalizing phases at each of the ten fibres by a spanning tree leaves **three distinct gain tables**. This only claims inequivalence by phase shifts with the base labels fixed, not graph nonisomorphism. A separate list of 50 binary words matches **all 45** pair quotas simultaneously modulo two for the displayed lift; it gives an actual compatible parity layer, not just consistent first moments. Neither result proves the full 50-word incidence problem.

Two exact negative tests for especially short grammars:

* **Four common repair rows cannot exist.** If four extra words supplied the four missing shifts on every pair, the 54 rows would have every column pair differing in parity in exactly 27 rows. For any three binary columns, the sum of their three pair Hamming distances is even, row by row. Here it would be 81. So the four missing pair entries cannot be filled by the *same* four global words.
* **Three affine lines minus four rows is impossible at modulus 18**, regardless of which six gains are tried. Suppose the 50 words came from three lists of 18 words, with each coordinate affine in the list index over $\mathbb Z/18$, followed by four deletions. At two coordinates having equal slope parity in a list, all 18 differences in that list have one parity. In two lists with the same such parity you would have at least 36 entries on that parity, whereas the final capacity is at most 27 and just four rows can be deleted. Hence the vector of three slope parities must distinguish all ten coordinates, impossible with just eight binary vectors. Similarly one full affine line mod 54 minus four rows would need ten distinct slope parities already in one bit.


For this specific six-number chart, the common-repair shortcut already fails **modulo 3 on just five fibres**. Normalize the four hypothetical repair words so column 0 is zero. Columns 1 and 2 both have multiset $\{0,0,1,1\}$ and their differences $\{0,0,1,-1\}$, so the four rows have pairs $(0,0),(0,1),(1,0),(1,1)$ in some order. Each of columns 3 and 4 has multiset $\{-1,0,0,1\}$; its differences from each of columns 1 and 2 are $\{-1,-1,0,0\}$. The two crossed rows force a 0. The remaining multiset then forces $-1$ on row $(0,0)$ and $1$ on $(1,1)$. Thus columns 3 and 4 must agree in every row, contradicting their required difference multiset $\{-1,0,0,1\}$. The same argument works modulo 9. The obstruction concerns four missing words, not the 50 present words.

The [Jacobian examples and tangent-sweep construction](https://arxiv.org/abs/2608.00222) motivate the separation between a short generator and the exact global fibre checks. Here the analogy is concrete: six numbers and a decoding rule reconstruct a graph, yet the same reduced list admits three distinct normalized lifts, and two plausible rules for finishing the missing entries fail by small integer identities. This is not an implication between the Jacobian examples and Moore existence.

Next: search for all 50 joint differences without three global affine rules, retaining the 45 quota vectors as an exact score; only then seek the remote adjacency and re-test all short routes. On the tournament side, search for other two-contact signatures whose mutual edit has a smaller independently adjustable coefficient than $9F_2$.
