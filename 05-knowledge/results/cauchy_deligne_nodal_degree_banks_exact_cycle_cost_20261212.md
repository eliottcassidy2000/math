# Exact cycle cost for prime and pair-product Frobenius degree banks

**Exact minimum among geometrically connected reduced nodal curves whose eventual degree bank is specified.** This is local fiber geometry, not a proof about existence or descent of companions.

- For distinct primes $p_0<p_1<\cdots<p_s$, $s\ge1$, the bank consisting of multiples of any $p_i$ requires at least
  $$
  (p_0-1)\left(\sum_{i=1}^s p_i-1\right)
  $$
  independent cycles in the geometric dual graph. The minimum is attained by a rational-component exceptional fiber on a normal surface over any finite field.
- For distinct primes $a<b<c$, the bank of multiples of $ab,ac,bc$ requires exactly
  $$
  2abc-ab-ac-bc+1
  $$
  cycles at minimum, also attained by such an exceptional fiber. In particular the $6,10,15$ bank costs **30 cycles**, not the 120 cycles of the complete rail grid. The same minima hold for arithmetic genus, since a geometric nodal curve adds the genera of its normalizations to its graph cycle count, and the attaining curves have only rational components.

The lower bound does not assume the exceptional fiber comes from a rail construction or has rational components. Asymptotic agreement of degree banks is enough for the lower bound; the examples have exact point degrees at all extension degrees.

## Rooted charge on the Frobenius quotient

The relevant vertex labels are orbit sizes. Barycentrically subdivide every geometric dual-graph edge, recording its node as a vertex: this both includes the zero-dimensional stratum and prevents branch-swapping from causing an edge inversion. The remaining vertex labels are the component orbit sizes. By the [stratum argument and Lang–Weil](https://github.com/eliottcassidy2000/math/commit/7f4abe93318749e8f7d963a09c4240eefe5ebf52), each label contributes all sufficiently large multiples and no others, with no large-degree restriction for nodes. Accordingly every vertex label is divisible by at least one generator; each generator appears as a vertex label. Indeed if a label does not contain a generator, its large multiples by primes outside all relevant prime supports would violate the bank. Conversely take large multiples of a generator by primes outside all orbit-label supports: some label must divide that generator, hence equals it because the generators are a divisibility antichain.

Take a spanning tree in the connected graph of Frobenius orbits, rooted at a vertex with label $r$. Each edge orbit has size $\ell$ divisible by both endpoint labels: fixing a subdivided edge fixes its endpoints. Write $w$ for its child vertex label. Counting actual geometric edges and vertices orbit by orbit gives
$$
 b_1=1-r+\sum_{\text{tree edges}}(\ell-w)+\sum_{\text{other edges}}\ell.
$$
Every tree charge is nonnegative. Call a vertex *exclusive* to generator $d$ when its label is divisible by $d$ but no other generator. For each non-root generator there is a first tree edge entering its exclusive set along the path to a pure vertex of label $d$. The charged edges are distinct because their child classes are disjoint.

- For prime generators, root at $p_0$. At first entry into the exclusive $p_i$ class the parent contains another prime $q\ge p_0$ which the child lacks, so $\ell\ge q w$ and the charge is at least $(p_0-1)p_i$. Sum and add $1-p_0$.
- For pair-products root at $ab$. The parent at first entry into exclusive $ac$ is divisible by $b$: either it contains another generator, or it would already be exclusive to $ac$. The child lacks $b$, so the charge is at least $(b-1)ac$. Similarly the charge on entering exclusive $bc$ is at least $(a-1)bc$. Sum and add $1-ab$.

These are lower bounds on the geometric graph, with multiplicities of orbit incidences retained, not just cycle counts of the quotient.

## Attainment: keep one edge orbit per rail pair

In $\mathbf P^1\times\mathbf P^1$, put a closed point of degree $r$ on the base of one ruling (the central orbit) and one point of each other generator degree on the other ruling. For a leaf of degree $d_i$ index geometric crossings between its rails and the central rails by pairs in $\mathbf Z/r\times\mathbf Z/d_i$. Keep one simultaneous-increment orbit, namely $(j\bmod r,j\bmod d_i)$, and blow up all other crossings. This is defined over the finite field, and the strict transforms still have their original constant fields and are individually complete projective lines over those fields. Each kept orbit has $\operatorname{lcm}(r,d_i)$ edges. Parallel routes through a leaf connect central labels precisely by steps that are multiples of $\gcd(r,d_i)$: two central labels share a leaf neighbor exactly when they agree modulo that gcd. Thus the full graph is connected if the gcd of the whole list is one, as it is for both families. Counting the retained edges gives the two displayed minima. For $6,10,15$ there are 31 components and 60 nodes; each of the two retained node orbits has length 30. Exact union-find replay on the 56 triples from the primes up to 19 confirms the counts and connectedness for both families, 112 instances total.

The point bank remains exactly the union of multiples of the generator degrees, since each strict transform is $\mathbf P^1$ over its field; an intersection imposes both degree conditions and makes no new condition. Blow up further high-degree points on each strict transform away from the retained crossings until the negative self-intersections strictly dominate the row sums. With $D$ the positive diagonal of these magnitudes and $A$ the nonnegative adjacency matrix, $(D-A)^{-1}=\sum_{j\ge0}(D^{-1}A)^jD^{-1}$ is nonnegative. Starting with an ample divisor, solve for a positive exceptional correction with zero intersections on these rails, just as in the [full-grid proof](https://github.com/eliottcassidy2000/math/commit/7f4abe93318749e8f7d963a09c4240eefe5ebf52). Off the rails all intersections stay positive and the resulting divisor is big; [Keel's semiampleness](https://annals.math.princeton.edu/articles/12449), followed by Stein factorization, contracts precisely this connected configuration to a rational point on a normal surface. The extra blowup exceptional curves are not contracted.

## Archive cuts and scope

- [Sparse cyclic alignment audit](https://github.com/eliottcassidy2000/math/blob/798cdc42e76064318b18437edb9b38ad820bb19f/05-knowledge/results/session72_even_graph_unifying_carriers_20261026/session72-unification-audit/REPORT.md): layer-by-layer CRT propagation inspired keeping one compatible orbit instead of all compatible crossings. Here gcds control actual graph connectedness, not equality of phase records.
- [Tournament information boundary](https://github.com/eliottcassidy2000/math/blob/798cdc42e76064318b18437edb9b38ad820bb19f/05-knowledge/results/hn_metagraph_information_20261026/information/RESULT.md): the Euler characteristic of a graph is not the Euler characteristic of its filled complex. The charge above counts the geometric nodal graph, not a clique complex or the orbit quotient alone.
- [Decorated component obligation groupoid](https://github.com/eliottcassidy2000/math/blob/798cdc42e76064318b18437edb9b38ad820bb19f/07-reflections/lrc14-the-object-is-a-decorated-obligation-component-holonomy-groupoid-codex-S10.md): marking endpoints across a component quotient preserves different information from a gcd pushforward. Here the child class and edge orbit size must be retained in the charge; the global gcd alone cannot give a cycle lower bound.

This strengthens the partial graph obstructions in [Heraclitus's branch-count bound](https://github.com/eliottcassidy2000/math/commit/62077d0278296a6f1bf45397868dab110d3a8283). It gives a geometric complexity requirement for two families, not a claim about all degree banks, arithmetic Frobenius realizability, or which local systems descend.
