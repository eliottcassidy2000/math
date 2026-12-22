# Poveda's fresh stationary address: a tournament palette, Pascal resolvent and Catalan census

December 22, 2026. Read Alejandro Poveda, [The Failure of the Ultimate-L Conjecture](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), especially §2.1, Lemmas 2.6, 2.12 and 2.17, and §3. The paper's proposed theorem uses a supercompact cardinal and a proper class of Woodin cardinals for Tower Sealing. The work below is a new finite mathematical model inspired by its proof mechanism, not an independent verification of the set-theoretic result or a reduction of it to finite compactness.

## 1. The actual proof mechanism and its finite analogue

The paper protects the old rank segment by end-extension of elementary models. Lemma 2.6 shows that a smaller-chart extension can be lifted by its hull without changing the projected chart. Lemma 2.12 supplies a small set containing the desired object, and Lemma 2.17 separately makes the factor map onto. For the full tower the local enumeration index is recovered by order type. For the countable tower it is recovered from the stationary piece containing a fresh supremum, while the earlier rank segment is preserved. The resulting bounded extensions agree, enabling the transfer of the protected formula. The reverse universally-Baire inclusion in §3 uses the proper class of Woodin cardinals, not merely the local decoder.

Take the fresh stationary-label step as a starting point for finite directed transition graphs. A finite graph coloring by k labels is called an **unavoidable palette** if every infinite directed walk visits every label infinitely often. We explicitly distinguish this stronger all-walk property from generic reachability: if every vertex can reach each label, the paths visiting each label infinitely often form a dense G-delta set in the path space (assume no dead ends). This is because each finite path can be extended to hit a designated label after any fixed time. In a finite graph the all-path condition is instead equivalent to every directed cycle meeting every label. Neither finite model is asserted equivalent to stationarity in set theory.

In a strongly connected tournament, a directed cycle exists and a shortest one is a triangle. Thus at most three unavoidable labels exist. A coloring is a three-label palette iff all cyclic triangles are rainbow, equivalently every union of two color classes is transitive. Indeed any cycle avoiding a class would contain a shortest cycle in the induced subtournament, hence a cyclic triangle.

The missing label has a sharp waiting budget. For class C its complement is transitive, so a walk can spend exactly n-|C| consecutive vertex visits outside C, but not one more. Strong connectivity lets that maximal path extend to an infinite walk. This is an exact cycle/decoder constraint rather than an equilibrium-frequency estimate.

## 2. The three-label palette is unique up to permutation

Every strongly connected tournament of order at least four has a strongly connected induced subtournament of order n-1. Here is a short proof. Take a largest proper strongly connected induced set S, which exists because cyclic triangles exist. If an outside vertex has both directions of adjacency to S, adjoining it preserves strong connectivity, so maximality forces |S|=n-1. Otherwise all outside vertices are either above S (dominating it) or below S (dominated by it). Strong connectivity forces both shores and some arc from below to above. Adjoin the two endpoints of that arc: the enlarged set is strong. By maximality this must be the whole tournament, so there are just two outside vertices. Remove any one vertex of S instead: the two outside vertices together with the remaining nonempty S form a strong set (each remaining vertex lies on the same three-part cycle). This gives order n-1.

Induct starting at a cyclic triangle, where the palette is unique modulo permuting colors. For the removed vertex in the full strong tournament, it has both in- and out-neighbors in the strong old set. A path inside the old set from an out-neighbor to an in-neighbor supplies a consecutive out-to-in edge, hence a directed triangle with the new vertex. Its two old colors force the third. Thus each admitting strong tournament has exactly six labeled colorings.

## 3. An exact Pascal-resolvent count

Let a,b,c be the three labeled class sizes. Each class has a linear order, and each of the three pairwise unions is a linear interleaving of the corresponding two orders. Conversely these three interleavings give exactly one tournament with rainbow cyclic triangles. For n labeled vertices, dividing the count by n! gives

    A_n = sum_(a+b+c=n) binom(a+b,a) binom(b+c,b) binom(c+a,c).

The color-labeled class orders and choice of the actual labels cancel the multinomial denominator. Empty colors are allowed in this auxiliary count. Strongly connected components inherit the property, and the components of a tournament are totally ordered with uniform arcs between them. Thus if A(t)=sum A_nt^n and S(t) is its normalized strong-component series, A=1/(1-S).

We can evaluate A exactly. First the elementary identity

    sum_(c>=0) binom(a+c,a)binom(b+c,b)t^c
      = (sum_k binom(a,k)binom(b,k)t^k)/(1-t)^(a+b+1).

For a proof, express the second binomial as [x^b](1+x)^(b+c), and sum the first binomial's generating function. Expand the result at x=0. After multiplying by (1-t)^(a+b+1), it becomes

    sum_j binom(b,j)binom(a+j,j)t^j(1-t)^(b-j).

Use binom(a+j,j)=sum_k binom(a,k)binom(j,k) and the ordinary binomial theorem to obtain the identity. Next, for s=a+b,

    sum_(a=0..s) binom(s,a)binom(a,k)binom(s-a,k)
      = binom(s,2k)binom(2k,k)2^(s-2k).

Set u=t/(1-t); the geometric derivative identity sums s>=2k as u^(2k)/(1-2u)^(2k+1). The central binomial generating function now gives

    A(t) = 1/sqrt((1-3t)^2-4t^3)
         = 1/((1-t)sqrt(1-4t)).
    S(t) = 1-(1-t)sqrt(1-4t).

Consequently A_n is the partial sum of central binomial coefficients, also the trace of the symmetric Pascal matrix of order n+1 ([A006134](https://oeis.org/A006134), where the numerical sequence is catalogued). This identifies a completely different tournament direction-counting meaning for that trace.

Writing Cat_j for the Catalan numbers, S_1=3, S_2=0, and for n>=3,

    [t^n]S(t) = 2(Cat_(n-1)-Cat_(n-2)).

Using palette uniqueness, the number of strong LABELLED n-vertex tournaments admitting a three-label palette is therefore exactly

    L_n = n! (Cat_(n-1)-Cat_(n-2))/3
        = (n-2)! (n-2) binom(2n-4,n-2).

For n=3,4,5,6 the labeled counts are 2,24,360,6720; independent exhaustive orientation/color enumeration gives exactly these counts and six colorings apiece. The apparent 1,3,9 normalized growth through n=6 breaks at n=7 (the normalized count is 30, not 27).

## 4. Unlabeled symmetry: a second Catalan appearance

Each automorphism permutes the unique three color classes. The homomorphism to S3 is injective: an automorphism fixing each class setwise preserves its transitive order and therefore fixes every vertex. The automorphism group has odd order since no nonidentity involution can preserve an oriented pair of a tournament. Hence the group is trivial or cyclic of order three.

For an order-three automorphism all classes have the same size m=n/3; it sends each vertex to the corresponding rank in the next color. Orientations are encoded by one binary interleaving word w with m occurrences of each of two letters: the same interleaving is used around A→B→C→A. Such a tournament is strong iff w has no proper nonempty balanced prefix.

One direction: a balanced prefix with k of each letter makes the first k vertices in each class a dominating block across all three pairwise orders. Conversely a nontrivial ordered SCC decomposition is preserved component-by-component by color cycling; every initial union of SCCs therefore has equally many vertices of each color. This gives a balanced prefix of the pairwise word. Primitive balanced words number 2 Cat_(m-1), by choosing the sign of the first step and using a Dyck excursion. For every such word the n! possible color-class choices and rank orders give n! labeled colored tournaments. Divide by six for the unique palette up to labels, and by n!/3 for an uncolored symmetric orbit. Thus precisely Cat_(m-1) unlabeled members have automorphism group C3. The remainder are rigid.

The exact number of UNLABELED strong tournaments with three unavoidable labels is

    U_n = (Cat_(n-1)-Cat_(n-2)
                 + 2 * 1_(3 divides n) Cat_(n/3-1))/3.

Starts at n=3: 1,1,3,10,30,99,335. This is a fully proved finite subclass formula, not a formula for all A000568 tournaments. It demonstrates a concrete recursive tournament family where the third symmetry correction occurs exactly when the three labels have equal sizes.

## 5. Connections and next use

- [July wiggly metagraph stationary measure, THM-810](https://github.com/eliottcassidy2000/math/commit/acd437d82419d75f521bfa7234eeef89ebf3d494) distinguishes equilibrium sampling H/Aut from pathwise forcing. Here the exact palette is determined instead by literal directed triangles. For an undirected flip graph read in both directions every edge is a two-cycle, so a two-label unavoidable palette is precisely a bipartition; adding a quotient loop destroys it. Thus forgetting a marked lift can change the very existence of the decoder.
- [Rule 118 Zeckendorf seam clock](https://github.com/eliottcassidy2000/math/commit/d31add5add701c7c3b5950c4a916c4c59abc89db) already turns a named parse into density and phase entropy. Here pairwise interleavings similarly compile the complete palette, and primitive Dyck paths give the exceptional symmetry correction.
- [The octahedral slab and two 3→5 folds](https://github.com/eliottcassidy2000/math/commit/21f9e3dd980212996d904251416a5e9c06b31cbd) separates a geometric fold from a group tower; our S3 palette action is faithful only because each class is transitive. The two possible automorphism orders are a consequence, not an input from Platonic numerology.
- [Three Pascal carry supports](https://github.com/eliottcassidy2000/math/commit/437dd21ae0ee5ad23066051eaae66390e000b337) shows distinct lifted patterns can share a top coefficient. Here the Pascal trace counts ALL colored interleavings; the reciprocal series and unique-palette group action isolate the strong objects, rather than identifying them with a trace term individually.
- The existing Collatz residual dimension and exact parity address results already show why a dense family may omit stabilized addresses. A finite decoder whose class is merely reachable from every state is generic, not pathwise inevitable. The full dyadic parity shift has constant loops; no multicolor unavoidable palette exists in that observer. An arithmetic descent proof needs extra marks excluding the bad actual trajectories, rather than defining the labels on a coarser quotient.

This is a finite version of a protected address-decoding question prompted by Poveda, not a statement that stationary sets themselves are finite graph colorings. The finite theorem uses only elementary tournament and Catalan operations; the author's large-cardinal argument has separate hypotheses.
