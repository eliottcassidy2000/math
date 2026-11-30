# A marked ribbon that realizes a count and seven times that count

**PROVED.** There are two explicit strong tournament constructions which accept the same nonempty tournament $M$. Write $H(M)$ for its Hamiltonian-path count and $Q(M)$ for its ordered covers by two directed paths, allowing either path to be empty. The constructions have counts
$$
 N(M)=25{,}899\,H(M)+38{,}266\,Q(M),\qquad 7N(M).
$$
In particular the four-vertex tournament used to encode Farey fractions gives the prime $1{,}354{,}007$ and its sevenfold. A transitive input gives the prime $80{,}249{,}644{,}331$ and its sevenfold, both beyond the independently replayed prefix. With suitable ordinal sums as inputs, this same construction can avoid every prescribed finite set of primes in the lower count. [Finite-sieve criterion and construction](SIEVE.md) · [Independent exact checks](ribbon.py)

**Gauss disk lower bound.** Let $c_{\mathcal H}$ be the limiting fraction of the disk with coordinate gcd equal to an attained tournament count. The admissible heights would give $c_{\mathcal A}=3/4-10/(441\zeta(2))$. Constructing ordinal products of the certified prefix and bounding the remaining prime tail gives $0\le c_{\mathcal A}-c_{\mathcal H}<9.314\times10^{-12}$. The exact contribution of the new paired prime can be included, as can infinitely many further coprime paired counts. **OPEN.** Equality still requires coverage of each admissible prime and each required sevenfold. [Exact disk calculation](DENSITY.md) · [Previous disk criterion](../prime_cycles_gauss_chanpak_20261129/CIRCLE.md) · [Prime and single-seven reduction](../chanpak_window_endgame_20261123/README.md)

## Which marked cycles survive?

Put anchors $v_0,\ldots,v_k$ in linear order and insert $t_i\ge0$ ordinary vertices between $v_{i-1}$ and $v_i$. Orient every pair forward except the consecutive anchor arcs $v_i\to v_{i-1}$. Marking the vertices in the tournament zeta and setting each repeated vertex variable to zero retains simple cycles. Its odd part counts vertex-disjoint packs, with a factor of 2 per cycle. In this ribbon a simple cycle spanning several anchor gaps must use the sole backward arc across every one of those gaps. Its anchors form a descending chain. The return path can use any subset of the ordinary vertices of the interval with the required parity. [Squarefree marked-zeta formula](../prime_cycles_gauss_chanpak_20261129/README.md) · [Interval proof and two-state transfer](../chanpak_backbone_20261115/BACKWARD_CHAINS.md)

Thus a pack is described by active and inactive gaps. Each maximal active run covering $T>0$ ordinary vertices has total coloured weight $2^T$. If $T=0$, its weight is 2 for an even run length and 0 for an odd one. Disjoint runs multiply. Every qualifying simple directed cycle is a prime cycle, and every odd simple cycle of the host is included.

This distinction matters for Zeckendorf. With three unit gaps, the three marked seam triangles have conflict graph a path. Their nonadjacent selections are the Zeckendorf digit strings. The empty selection, three singletons and one disjoint pair have total coloured weight $1+6+4=11$. The full host has $3^3=27$ paths because it also contains cycles crossing several seams. The unrestricted conflict-graph theorem explains why keeping only the seam triangles cannot be iterated as an arbitrary path-of-conflicts construction. [Zeckendorf faces on the ribbon](../zeckendorf_aliquot_permutohedron7_20261130/README.md) · [Full conflict obstruction](../session313_zeckendorf_target_selection_20261113/FIBONACCI_CONFLICT.md)

## Two actual tournaments with proportional counts

Distinguish one central gap of positive width $m$. Write the widths of each flank from the outside **toward** this gap. For a flank $w$, let $a(w)$ be the sum of pack weights with the central gap inactive. Let $b(w)$ be its contribution with that gap active and its own $2^m$ weight factored out. Concretely, a terminal active run of the flank that touches the active gap receives $2^T$ even when $T=0$, since it belongs to the central positive run. All other runs use the preceding rule. This definition gives the following finite sums directly from the marks.

| Flank widths | $a$ | $b$ |
|---|---:|---:|
| $(3,0,1,0)$ | 89 | 106 |
| $(3,0,0,1,0,0)$ | 291 | 361 |
| $(1,0,0,0,2,0,0)$ | 291 | 371 |
| $(5,0,0,1,0)$ | 623 | 722 |

For left and right flanks $L,R$, the whole width word is $L,(m),\operatorname{rev}(R)$. If the central gap is inactive, the two flank weights multiply. If active, the two adjacent terminal runs share one central cycle, whose weight factors across its ordinary vertices. Consequently the full count is
$$
 a(L)a(R)+2^m b(L)b(R).
$$
Use the first two rows for the lower host and the last two for the upper host. Both products scale by seven since $623=7\cdot89$ and $371\cdot722=7\cdot106\cdot361$. This is a sum of two physically distinguished contributions, each of which is a product of flank counts.

Now substitute an arbitrary nonempty tournament $M$ for the $m$ ordinary vertices of the central gap. Its contacts to all outside vertices are uniform. A spanning path visits $M$ in at most two runs. To leave $M$ and return, it must pass from the right-hand side to the left-hand side of the gap along the unique backward arc over that cut. A simple path can use this arc only once. Thus the count is $c_1H(M)+c_2(Q(M)-2H(M))$ with $c_i$ determined entirely by the exterior. For a transitive input of order $m$, $H=1$ and $Q=2^m$. Comparing $m=1,2$ with the flank formula fixes $c_2=b(L)b(R)$ and $c_1=a(L)a(R)+2c_2$ for every input. The host with one central vertex is strong because its anchors are strong and each ordinary vertex is between the extreme anchors. Uniformly substituting any nonempty tournament preserves strong connectivity, using an outside directed cycle through the substituted site if a path between module vertices is needed. This proves the two identities and their quantifiers.

| Inserted module | $(H,Q)$ | Lower prime | Upper count |
|---|---:|---:|---:|
| Four-vertex Farey tournament | $(5,32)$ | 1,354,007 | 9,478,049 |
| Transitive, order 9 | $(1,512)$ | 19,618,091 | 137,326,637 |
| Transitive, order 21 | $(1,2^{21})$ | 80,249,644,331 | 561,747,510,317 |

**FINITE-EXACT.** Trial division certifies the three displayed primes. The last pair has orders 41 and 44. The checker uses whole-ribbon interval enumeration for the transitive examples, interpolates the compressed path coefficients, and tests substitution against direct Hamiltonian subset enumeration on 375 small hosts. With the displayed flanks it can also produce the literal outgoing rows. The construction extends the earlier proportional two-cover readers, including a one-vertex extension with coefficients $(13,18)$. [Earlier sevenfold extension](../chanpak_moonshine_prime_blocks_20261118/UNIFORM_SEVENFOLD_EXTENSION.md) · [Earlier compensation across ordinal blocks](../fermat_flip_stern_20261117/FACTOR_SEVEN.md)

## Using a two-gap disk ribbon as the input

The concurrent disk construction labels a strong tournament $R(a,b)$ by two positive gap widths. Set $x=2^a$ and $y=2^b$. Its cycle packs give $H=(1+x)(1+y)$ and
$$
 Q=8xy+4y(3^a-1)+4x(3^b-1)+2(3^{a+b}+1).
$$
Inserting this actual tournament into the two hosts gives an elementary obstruction to a prime. Modulo 3 one has $Q\equiv 2(1+x)(1+y)$, hence $N\equiv 2(1+x)(1+y)$. Either odd gap forces $3\mid N$. At the even gaps $(2,10)$ the module has $(H,Q)=(5{,}125,2{,}073{,}188)$ and the hosts on 35 and 38 vertices realize the prime $79{,}465{,}344{,}383$ and its sevenfold $556{,}257{,}410{,}681$. The checker recomputes the two slot counts from the 15-vertex module's literal arcs and verifies primality by trial division. [Two-gap disk coordinates and slot-count proof](../gauss_disk_marked_ternary_tournament_20261130/README.md) · [Exact check](ribbon.py)

## What the graph operations contribute to a target proof

The summand graph allows an integer sum when two numerical parents are available. The multiplicand graph records divisibility. For a tournament ordinal sum, paths concatenate, so the pair $(H,Q)$ multiplies coordinate by coordinate, and equal copies can be used. The marked gap implements the sum **after** those two products have been computed. It supplies a particular addition rule on physical data. The full numerical summand graph would require a construction for its other additions as well. At the thirteen-zero-gap rank drop, for example, the inherited separator is $(47,56)^t(47,56)$, so it forces a factorization where arbitrary addition might have suggested a prime. [THM-362, operation graph shadows](../../../01-canon/theorems/THM-362-natural-operation-graph-shadows.md) · [Strict summand and multiplicand saturation](../summand_multiplicand_growth_20261111/README.md) · [THM-3166, ordinal path-cover multiplication](../../../01-canon/theorems/THM-3166-falling-factorial-order-join-path-colour-transform.md) · [Corridor factorization, wave 16](../chanpak_waves_20261113/README.md#wave-16-the-corridor-theorem-the-backward-tribonacci-zero-singer-13-and-the-decoders-limits)

For a prescribed prime $p$ the exact inverse problem in the new construction is to realize one module satisfying $25{,}899H(M)+38{,}266Q(M)=p$. It is finite for each $p$, since $Q(M)\ge 2^{|M|}$ by assigning each subset and its complement to the two slots. In particular $2^{|M|}\le(p-25{,}899)/38{,}266$. A solution certifies both $p$ and $7p$ at once. There is also a lower bound $Q(M)\ge (|M|+1)H(M)$, since all cuts of all spanning paths are distinct ordered two-path covers. Slot exchange pairs the covers without fixed points, so $Q(M)$ is even. Two targets chosen before the search show where this reader fails.

| Target prime $p$ | Required $H(M)$ modulo 38,266 | Consequence of $H(M)\le p/(25{,}899+2\cdot38{,}266)$ |
|---:|---:|---|
| 613,567,049 | 13,657 | The upper bound is 5,990. |
| 4,294,969,319 | 29,315 | The only candidate gives $Q(M)=92{,}399$, which is odd. |

Both primes and both of their sevenfolds have witnesses from the one-apex construction. The same search realizes the first prime above the separately reported higher prefix and band, $34{,}359{,}740{,}407$, and its sevenfold. [Preselected targets and physical certificates](TARGETS.md) · [Odd-cycle census at all six prescribed heights](MARKED-TARGETS.md)

The plain ribbon family has sparse support even after all ordinal products. The substitution theorem admits arbitrary internal tournaments, but neither the graph laws nor numerical Zeckendorf addresses prove that these paired readers cover every required prime. [Sparse-support theorem for plain ribbons](../chanpak_backbone_20261115/BACKWARD_CHAINS.md) · [Earlier physical Zeckendorf selection and its limits](../session313_zeckendorf_target_selection_20261113/README.md)
