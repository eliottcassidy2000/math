# Quadratic adaptive cyclic-triple reconstruction of regular prime tournaments

A named cyclic-triple query returns one bit: whether the three named vertices induce a directed cycle. Let T be an unknown labeled regular prime tournament of odd order n≥5; every outdegree is m=(n−1)/2. The target is its named full orientation modulo the literal global converse, not isomorphism with arbitrary relabeling.

**Theorem.** There is a deterministic adaptive algorithm using O(n²) such binary queries, with no root-arc orientation bits given. In particular the earlier branch-by-branch O(n²·2^(k−1)) method, where k is the number of rooted link components, can be replaced by a shared quadratic bank and at most k−1 additional one-bit sign queries. Combined with the elementary paired-regular-prime injection [proof](https://github.com/eliottcassidy2000/each-problem/commit/0f35586ed5ecb887d4e56d5d4fb3e8f070ede750), this gives worst-case Θ(n²) adaptive query complexity. No optimal leading constant is asserted.

## 1. Query the root, and a common four-triple bank

Choose r and query all binom(n−1,2) triples containing it. Its cyclic-triple link consists of edges O→I between its unknown two shores, O=r's outneighbors and I=r's inneighbors. Each component of the link is connected and bipartite, with a nonempty shore on either side: regularity forbids isolated vertices (an O vertex with no wins into I would have at most m−1 wins, likewise an I vertex with no loss to O would have too many). Choose an arbitrary representative bipartition at each component and a spanning tree of its link. The only missing information about r's orientations is one relative sign per component.

For every pair of components, query the four triples on the union of one link tree edge from each component, for every pair of tree edges. Each tree has c_i−1 edges; hence the entire four-triple bank costs at most 4Σ_{i<j}(c_i−1)(c_j−1)≤2(n−1)² queries. Queries need not be repeated.

For one such quartet, write a,b in component A and c,d in B in the chosen representative shore order. Let x,y,z,w be cyclic indicators on abc,abd,acd,bcd. Under the **same relative sign** (we may globally converse to make a,c in O), known directed arcs form a→b→c→d→a. Thus
\[
x+z=1,\quad y+w=1.
\]
Under **opposite relative sign** we instead have a→b→d→c→a, so
\[
y+z=1,\quad x+w=1.
\]
These are exact: each pair tests the opposite orientations of one unknown same-shore diagonal. Both hypotheses remain possible iff x=y and z=w=1−x. Otherwise the quartet determines the relative sign bit uniquely. Call a component pair decisive if some queried quartet determines it. On every decisive pair we can therefore read all same-shore arcs from the same bank (every vertex is on a tree edge). Record the decisive graph D on component indices, with its verified relative-sign relations. Consistency is automatic because the queries came from T.

## 2. The nondetermining quartet pairs are completely rigid

Suppose a component pair is not decisive. Work in the actual shore labels. On every pair of tree edges a→b and c→d with a,c∈O, b,d∈I, common feasibility says x=y, equivalently c→a iff b→d. Hold c,d fixed and follow the connected tree in A: all a in O_A have the same orientation toward c, and all b in I_A the opposite corresponding orientation toward d. Follow the connected tree in B to get uniform same-shore orientation between the two components, opposite in the two shores.

Moreover this orientation is *forced by sizes*. For a component A with a sites in O, b in I, and e link edges, the number of losses from O_A to O outside A equals e−a(a+1)/2. The number of wins from I_A to I outside A equals e−b(b+1)/2. Both follow by summing the regular scores, since O_A has no winning cross contact outside I_A and I_A wins every unmatched cross contact. If a nondetermining B beats A uniformly on O (and loses uniformly on I), these budgets give
\[
a\,a_B\le e-a(a+1)/2,\qquad b\,b_B\le e-b(b+1)/2.
\]
Use e≤ab and divide by the positive a,b to deduce c_B=a_B+b_B≤(a+b)/2−1=c_A/2−1. In particular if c_A≤c_B, B cannot beat A on O.

Sort components by increasing c_i (arbitrary order for ties). Therefore every nondetermining pair A<B is exactly ordered by the size order on O, and oppositely ordered on I. This determination holds independently of the unknown sign choices; cross-shore unmatched arcs always run I→O.

For decisive A<B, at least one of the same-shore arcs must violate those size-ordered baseline directions: if all were the baseline, all quartets would have both feasible sign hypotheses. We may read a specific such anomalous arc from the bank using the known relative sign of A,B within its connected component of D. Its two endpoints lie in the same shore.

## 3. A single-bit interval transport resolves remaining sign hypotheses

For a decisive pair A<C and any B strictly between them which lies in a different connected component of D, both A,B and B,C are nondetermining. All their same-shore arcs are therefore size-ordered as above. Choose an actual anomalous same-shore arc between A,C. Under the arbitrary global sign of their D-component it is either c→a on O (reverse of smaller-to-larger), or a→c on I (reverse of larger-to-smaller).

For any fixed vertex b∈B, query the triple abc. If b lies on the **same** shore as the anomalous endpoints, the two size-ordered arcs through b make a directed cycle. If b lies on the opposite shore, the unmatched-cross rule makes it dominate or lose to both endpoints, so the triangle is transitive. Thus this one cyclic-triple bit determines B's shore sign *relative to the sign of the D-component of A,C*. The rule is unchanged by global converse. No individual root-arc query is used.

Form an enlarged sign-constraint graph by connecting every such intermediate component to A (skip vertices already in its D-component). This graph is connected. Indeed every cut between consecutive size-sorted components must be crossed by at least one decisive pair. Otherwise all crossing component pairs are nondetermining, hence uniform size-ordered on O and oppositely on I; together with the unmatched cross arcs, the root plus *all* vertices of the initial component segment is a proper nontrivial module, contradicting primeness. A decisive edge crossing the cut provides an interval whose every component is connected in the enlarged graph (intermediate ones either already connected in D, or joined by the one-bit rule). Therefore each consecutive pair of indices lies in a connected interval, and the enlarged graph is connected.

We need not query all interval transports: select a spanning tree of the connected enlarged graph after contracting the known D-components. At most k−1 queries suffice to determine all signs modulo global converse. Their anomalous witness edges and intermediate vertices can be chosen from the already-read bank.

## 4. Finish by directed-path inference

Once signs are known, all root arcs and cross-shore arcs are known (by the original root link bits). Repeatedly choose an unknown arc uv with a directed two-edge path u→w→v or v→w→u through already-known arcs. Its cyclic-triple bit determines uv exactly, so each such query resolves one new arc.

If unresolved arcs remain and no such path exists, consider their undirected graph. Any nontrivial connected component lies inside one shore, hence is proper. Each outside vertex has all arcs to that component known; for the endpoints u,v of any unresolved edge in the component, their arcs to the outside vertex must point in the same relative direction (else there is a queryable directed two-path). Connectedness propagates uniformity to every member. The component is thus a module of T, impossible. The inference process must finish with at most binom(n,2) further bits.

Total: binom(n−1,2)+4Σ_{i<j}(c_i−1)(c_j−1)+(k−1)+binom(n,2)≤3n²+O(n) queries. The argument uses primeness both to connect the interval sign constraints and to finish the unknown-arc closure. Regularity is essential in ordering the nondetermining component pairs by their size. For the extremal k-component examples on 5·3^(k−1) vertices the initial rooted observations genuinely admit 2^(k−1) relative shore assignments, as proved [here](https://github.com/eliottcassidy2000/math/commit/40e7f88db49069768f146a2529d2e54502d8cd23), yet only k−1 extra transport bits are needed after the common quadratic bank.

## Context and independent tests

The full named cyclic-triple bank characterizes prime tournaments up to converse ([Boussaïri–Ille–Lopez–Thomassé, The C3 structure of tournaments](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf)). We use the local bit constraints and regular scores instead of querying every triple. Related archived ideas: [rooted observation graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), [regular carousel shore repair](https://github.com/eliottcassidy2000/each-problem/commit/d672b44fac58ecce0486c7a8341e397ceed0202a), and [class spectral projection S191](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f). The new step is interval transport for binary shore signs across the nondetermining size-ordered pairs. This solves the adaptive quadratic-order question under the stated promises, not arbitrary nonregular prime boards, full nonadaptive compression, or an unrestricted conjecture.
