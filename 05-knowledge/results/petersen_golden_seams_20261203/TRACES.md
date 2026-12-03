# What seven, eight and nine returns measure

**PROVED.** Give a walk in the quotient its composed permutation of the five addresses. Equivalently, give an unramified prime the Frobenius permutation of the five roots of the golden quintic. Both permutations belong to the affine group
\[
G=\{x\mapsto ax+b:a\in\mathbf F_5^\times,\ b\in\mathbf F_5\}.
\]
The common observable is the integer \(f_m(g)=\#\operatorname{Fix}(g^m)\). It is independent of the choice of addresses. Subtracting one removes the constant functions and gives the trace \(\chi(g^m)\) on the four-dimensional sum-zero representation. [Moore loop transport](../moore_loop_insertion_tworegular_obstruction_20261203/README.md) · [Prime weights and analytic estimates](PRIMES.md)

| Transport | Elements | Cycle lengths | \((f_7,f_8,f_9)\) | \(f_2\) |
|---|---:|---|---|---:|
| Identity | 1 | 1,1,1,1,1 | 5,5,5 | 5 |
| Nonzero translation | 4 | 5 | 0,0,0 | 0 |
| Slope −1 | 5 | 1,2,2 | 1,5,1 | 5 |
| Slope 2 or 3 | 10 | 1,4 | 1,5,1 | 1 |

A slope different from 1 has one fixed point and acts on the four remaining points by multiplication around that point. This proves the table. Consequently, for any list of \(M\) loop transports, with repetitions and \(R_j=\sum f_j\), the number of nonzero translations is \((5M-R_8)/5\). Writing this number as \(t\), the number of identities is \((R_7-M+t)/4\), and the number of slopes −1 is \((R_2-R_7)/4\). The duplicate reading \(R_9=R_7\) is a consistency check. No power trace separates the two inverse quarter-turn slopes or two different translations. Recording the composed affine map resolves those distinctions. For two based quarter turns with slopes \(a,c\) and centers \(s,t\), their commutator (composition from right to left) translates by \((1-a)(1-c)(s-t)\). This follows by subtracting the intercepts of the compositions in opposite orders. Different centers therefore generate a nonzero translation and, together with either quarter turn, the whole group.

For a quotient square with nonzero translation all three return counts vanish and the fifth return fixes all addresses. For a simple odd quotient cycle the counts are \((1,5,1)\). They detect its fourfold closing time. For an unramified prime with cyclotomic projection 1, the same trace at the first power is either +4 or −1. These are pointwise identities. What fraction of a specified set of loops lies in each class is a separate property of its graph.

## A closed-walk model with exact cancellation

**PROVED.** Take any finite directed graph with adjacency matrix \(A\), and replace each arc by 20 distinguished choices labelled by all elements of \(G\). A primitive closed walk means a cyclic edge word of least period equal to its length. For length \(m\) let \(P_m\) sum its ordinary augmentation trace over primitive cyclic words, weighting each by \(m\). Then
\[
 P_m=\sum_{d\mid m}\mu(d)20^{m/d}\operatorname{tr}(A^{m/d})\nu_d,
 \qquad
 \nu_d=\mathbf1_{2\mid d}+\mathbf1_{5\mid d}+2\mathbf1_{4\mid d}.
\]
Indeed each nonempty rooted base walk of length \(j\) has exactly \(20^{j-1}\) decorations for each product: choose all letters except the last. The mean of \(\chi(g^d)\) over the group is \(\nu_d\) by the table. For a length-\(m\) rooted word, the indicator of exact period \(m\) is the sum of \(\mu(d)\) over the divisors for which it is a \(d\)-fold repeat. A repeat has product conjugate to the \(d\)th power of its root product. Summing and dividing into rotation classes proves the formula.

For **every** base graph this gives
\[
 P_7=P_9=0,\qquad P_8=-20^4\operatorname{tr}(A^4).
\]
On a tournament \(\operatorname{tr}(A^4)=4c_4\), where \(c_4\) counts directed four-cycles up to rotation. A length-four closed walk with a repeated vertex would contain a loop or a two-cycle. Across all labelled tournaments of order \(n\), each four-set supports three possible unoriented cyclic orders, each cyclically directed in either of two ways with probability \(2/16\). Thus the mean \(\operatorname{tr}(A^4)\) is \(3\binom{n}{4}/2\), namely \(105/2,105,189\) at orders 7,8,9. Adjoining a source or sink to a tournament leaves *all* nonempty closed-walk traces unchanged. The trace here distinguishes a directed four-cycle from a transitive four-set and cannot infer an appended vertex. The earlier 7–8–9 modular-curve equalities and the ninth-site loss of one raw cut plus degrees use different observations. [Modular levels](../modular_789_bridge_20261116/README.md) · [Tournament observation threshold](../five_site_fermat_lifts_20261203/CUTS.md)

For the base consisting of one vertex and one loop, at every even \(m\) we obtain \(P_m=-20^{m/2}+O(\tau(m)20^{m/5})\). In the divisor formula the only contributing squarefree divisor below five is 2. At length eight the sum over *primitive* fourth-length roots repeated twice is +158,800. Roots repeated four and eight times add +1,140 and +60. Their sum is +160,000, and the length-eight primitive contribution is −160,000. This is an exact finite analogue of a positive prime-square term. Uniformity of edge labels is part of its construction. The 280-vertex lifts use one label per edge and require their own transport counts. [Actual nonbipartite lifts](TRANSPORT.md)

The four tables \(L_a(x,b)=ax+b\) give four mutually orthogonal Latin squares of order five. Each is Latin because \(a\ne0\); two distinct slopes recover \(x,b\) uniquely from their outputs by subtraction. They describe the available charts. Selecting a compatible chart on every physical edge is the global problem. The 56-symbol Moore grid instead has coupled near-orthogonal squares with specified missing and doubled entries. The two Latin statements have different orders and different incidence conditions. [Coupled order-56 squares](../moore57_coupled_latin_matrices_20261126/README.md) · [Order-55 closure squares](../moore_order55_closure_squares_20261128/README.md)

Run `python3 traces_check.py` from this directory for the group table, inversion counts, small primitive-word tests and seven/eight/nine evaluations.

## The eighth trace distinguishes the actual Gewirtz covers

**PROVED at all odd lengths; FINITE-EXACT at length eight.** For the *horizontal* graph alone, write \(B\) for its adjacency and \(A\) for the quotient adjacency. At every odd \(m\),
\[
 \operatorname{tr} B^m=\operatorname{tr} A^m.
\]
In fact every odd closed quotient walk has slope 2 or 3 and exactly one starting address that closes, even for walks that backtrack. This gives the same zero augmentation trace on the subset of primitive odd walks as well. At even lengths the offsets can be detected:

| Rooted walk trace | Length 7 | Length 8 | Length 9 |
|---|---:|---:|---:|
| Gewirtz quotient | 9,676,800 | 101,319,680 | 994,775,040 |
| First horizontal cover minus quotient | 0 | 15,853,280 | 0 |
| Second horizontal cover minus quotient | 0 | 15,923,280 | 0 |

The eighth trace separates the actual horizontal graphs by **70,000**. Full lifts include the internal pentagon edges; their independent isomorphism obstruction is the distribution of rooted pentagon counts. The table uses every rooted closed walk with multiplicity. It uses ordinary adjacency powers, whereas the earlier freely decorated primitive-walk formula uses a different ensemble. Run `python3 horizontal_check.py` to generate all three adjacency operators and compute the traces by pairing integer path counts from each root.

## The least cover that carries a tournament on each pentagon

**PROVED.** Consider the horizontal matching graph with five addresses above each vertex of a connected quotient, and assume the loop group is all of \(G=\operatorname{AGL}(1,5)\). To put a tournament on the five addresses at every vertex with every matching an isomorphism requires a connected cover of the quotient of degree **at least four**. Degree four suffices. If a tournament and its converse are identified, the minimum is **two**. For the Petersen slopes \(\pm2\) this latter cover is the usual bipartite double cover of the quotient.

At one basepoint select a labelled tournament \(T\) on the addresses. Propagating it along paths is well-defined exactly when all based loop transports stabilize \(T\). An involution cannot preserve a tournament: it would transpose two vertices and reverse the arc between them. Every subgroup of \(G\) stabilizing \(T\) consequently has odd order dividing 20, hence order at most five. A connected covering which permits such a choice therefore has degree at least four, by the subgroup index for the preimage of the stabilizer under the surjective loop action. This argument also works for covers that retain more distinctions than the loop action does.

For equality use a cyclic tournament on \(\mathbf F_5\), selecting one winning difference from \(\{1,-1\}\) and one from \(\{2,-2\}\). Its stabilizer contains every translation. Its four translates under the *multiplier* group are four distinct labelled orientations: multiplier −1 gives its converse, and multiplier 2 squares to −1, so 2 acts on the four choices as a four-cycle. The cover whose states are these four choices carries the desired orientation, by construction. Collapsing each pair of converses gives a transitive two-state cover; each slope \(\pm2\) exchanges its two states. Degree one is impossible even with this identification, since the subgroup preserving an individual orientation would then have index at most two in \(G\), contradicting the odd-order bound. This gives a finite transport instance of the repository's distinction between a family over labelled inputs and a section invariant under base loops. [Finite families and equivariance](../shadow_entropy_prescribed_switch_20261202/PAPER.md)

In an actual tournament of order 7, 8 or 9, a five-cycle automorphism fixing the other sites forces this same cyclic tournament on its support. The 2, 3 or 4 outsiders each see the entire support uniformly. The concurrent exact census gives 4, 12 and 48 isomorphism classes with such an automorphism, of which 2, 0 and 8 are self-converse. Selecting a generator multiplies the counts by four. The phase at the Petersen seam permutes the four possible support orientations; an individual one returns at the fourth power. [Tournament census and support proof](../golden_prime_seams_20261203/FIVE.md)
