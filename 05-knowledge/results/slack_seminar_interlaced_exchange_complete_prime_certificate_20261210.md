# Interlaced exchange gains, minimal genuine tour banks, and a two-contact cover

## A complete two-switch certificate in a fresh prime-power direction

Start with a directed projected Hamilton cycle \(\sigma\) and any bank of admissible successor exchanges on disjoint pairs of tails. In the next abelian voltage layer let exchange \(i\) have total gain \(w_i\), the sum of the two voltage changes at its tails. Let \(b\) be the old drift. Make the graph \(G\) on exchanges by joining pairs whose endpoints alternate around \(\sigma\).

**Theorem.** For \(S\subseteq V(G)\), switching exactly \(S\) leaves one projected cycle if and only if the principal adjacency matrix \(G[S]\) is invertible over \(\mathbf F_2\) (including the empty matrix). Such a switch changes the drift by \(\sum_{i\in S}w_i\). The subgroup spanned by all possible changes is **exactly** the subgroup spanned by \(w_i+w_j\) on interlaced pairs. In particular, if the next deck is \(C_{p^a}\) and \(b\) is not a generator, **some admissible subset yields a generating return if and only if two interlaced exchanges do**. This strengthens [Gauss's two-switch construction](gauss_lovasz_third_direction_post_tour_interlaced_switch_20261210.md) to a completeness assertion for any disjoint bank. [Gauss's concurrent induction](gauss_lovasz_iterated_interlaced_switch_any_missing_rank_20261210.md) supplies such banks along an explicit arbitrarily long chain; the present criterion is an exact certificate at each fixed step, not a claim that the exchange bank reproduces itself in arbitrary covers.

The first test is the [Cohn–Lempel circuit-nullity identity](https://doi.org/10.1016/0097-3165(72)90010-6). Here is a short proof in these coordinates. Color the cycles of the switched permutation by binary constants, one bit per cycle. Along the original cyclic order the increments of this coloring vanish except at exchanged tails. Both tails of exchange \(i\) have the same increment \(t_i\), since the new successor equations exchange the two following values. Between the two tails the sum of increments is \(t_i\) plus the sum of \(t_j\) over the chords interlacing \(i\). For the new successor equations to hold it must instead equal \(t_i\). Thus \(G[S]t=0\). Conversely each kernel vector gives a consistent set of increments (every increment occurs twice), and choosing one additive constant gives a switched-cycle coloring. The number of cycles is \(1+\dim\ker G[S]\).

For the gain claim, a nonsingular alternating binary principal matrix has an odd number of perfect matchings: in the determinant expansion any permutation with a cycle of length at least three pairs with its reversal, leaving exactly the products of disjoint transpositions in characteristic two. Choose any of those matchings. The total gain is a sum of interlaced pair gains, and every interlaced pair is itself legal. This proves equality of generated subgroups. Modulo \(p\), a nonzero total gain implies at least one nonzero pair gain. Adding it to the old drift therefore generates \(C_{p^a}\), and repeating the projected tour \(|C_{p^a}|\) times visits every lifted label. One exchange never suffices because it alone splits the cycle.

The statement for a cyclic deck of composite non-prime-power order genuinely differs. Use four mutually interlaced chords, legal gains \(1,5,5,5\) modulo 15, and \(b=0\). Every pair gain is 6 or 10, both nongenerators, but all four give 16, a generator. The all-four principal matrix has determinant 1 over \(\mathbf F_2\) (there are three perfect matchings). The voltage weights can be placed independently on one alternative edge per exchange. Thus testing every prime separately by pairs does not construct a common pair. The single-prime exchange certificate and the requirement of one marked choice across primes are different.

## Full 18-switch census on the 144-vertex cycle

For Gauss's original projected cycle, the cyclic word of exchange IDs is

    12 8 12 4 15 2 15 7 9 1 5 9 13 6 13 5 16 0 16 8 10 2 3 10 14 7 14 3 17 1 17 6 11 0 4 11

The 18 exchange labels are those of the linked replay, numbered from zero. The initially alternative pairs are 9,10,11; all others have initial base edges. The count of alternatives starts at 6, and selecting an exchange changes it by \(-2\) on those three labels and \(+2\) elsewhere. The full census (all \(2^{18}\) subsets, not only pairs) is:

| Alternatives on the returned cycle | 6 | 10 | 14 | 18 | 22 | 26 | 30 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Projected Hamilton cycles | 27 | 414 | 1497 | 2221 | 1497 | 414 | 27 |

There are 6097 possible switch sets giving one cycle. In the extra ternary coordinate 2275 give zero drift and 3822 give nonzero drift. The projected adjacency has a \(K_6\) on \(0,1,2,6,7,8\), one pendant leaf at each of those vertices, and three length-three paths joining a perfect matching of that core: \(1-9-5-6,\ 2-10-3-7,\ 0-11-4-8\). This is recoverable directly from the endpoint word. A standalone matrix replay follows.

~~~js
const W = [12,8,12,4,15,2,15,7,9,1,5,9,13,6,13,5,16,0,16,8,10,2,3,10,14,7,14,3,17,1,17,6,11,0,4,11], p = Array.from({length:18},()=>[]);
W.forEach((j,i)=>p[j].push(i));
const R=p.map(([x,y])=>p.reduce((m,[u,v],j)=>
 m ^ ((Number(x<u && u<y)^Number(x<v && v<y))<<j),0));
const freq={}, size={};
for(let S=0;S<(1<<18);S++){
 const P=new Int32Array(18);let out=6, k=0, ok=true;
 for(let i=0;i<18;i++)if(S&(1<<i)){
  out += (i>=9 && i<=11)?-2:2; k++;
  let x=R[i]&S;
  while(x){const b=x&-x, j=31-Math.clz32(b);if(P[j])x^=P[j];else{P[j]=x;break;}}
  if(!x){ok=false;break;}
 }
 if(ok){freq[out]=(freq[out]??0)+1;size[k]=(size[k]??0)+1;}
}
console.log(freq,size);
~~~

## Minimum whole-tour bank, with genuinely different prefixes

The post-tour switches do not require any new compatible whole tour. For comparison, there is a sharp abstract construction **within** the whole-tour model of [Shannon's prefix theorem](https://github.com/eliottcassidy2000/math/commit/c8bcb97572226e053740beae11d5738b0fd06f46). Let \(A=C_q\oplus C_p^{d-1}\) with \(q\) a positive power of \(p\), \(q\ge d-1\). Any bank of fixed quotient Hamilton tours producing a Hamilton lift by concatenating full blocks has at least \(d\) tours: its closing returns must generate \(A\), since all block starts lie in a coset of their span, and \(A/pA\) has rank \(d\).

This bound is attained on an explicit directed tournament quotient, with all \(d\) prefixes distinct. Use one baseline \(T_0\), then \(T_i\), \(1\le i<d\), with closing returns \(e_0\) and \(e_0+e_i\) respectively. Require \(f_i(v)-f_0(v)\in \langle e_i\rangle\) for every quotient vertex \(v\). Give each \(i\) a distinct row of the \(C_q\) coordinate, arranged in order \(d-1,d-2,\ldots,1\) around the row clock. In row \(i\), choose \(T_i\) iff every lower ternary/general \(p\)-ary digit \(x_1,\ldots,x_{i-1}\) equals \(p-1\); otherwise use the baseline. This set is invariant under its private displacement \(e_i\), so translation by the prefix differences leaves the visited starting set unchanged after subtracting the common \(f_0(v)\). The visit sets therefore partition the deck at every quotient vertex. After a row-clock lap the digit vector increments by one in base \(p\): the high-to-low order tests the old lower digits before altering them. This return is a single \(p^{d-1}\)-cycle, giving a single Hamilton cycle on the whole cover.

To realize the prefix hypothesis, place a separate four-vertex port for each \(i\) on a quotient cycle, between separator vertices. Use internal order \(1,2,3,4\) for the baseline and \(3,1,4,2\) for \(T_i\) at its own port. These contain no oppositely oriented arcs; joins into and out of the separators are compatible as well. Complete every unused unordered pair arbitrarily to a tournament. Mark the alternative entrance at port \(i\) by \(e_i\), the common closing edge by \(e_0\), and the other edges used in the bank by zero. Add spare separator vertices if needed so the closing edge is distinct from every switch. Each \(T_i\) differs from the baseline exactly by its indicated local order change, and its only voltage difference is in the line \(\langle e_i\rangle\). This attains \(d\) for unbounded rank with a longer cyclic row clock, and for elementary-abelian decks whenever \(d-1\le p\). It does not solve the rank-\(d>p+1\) elementary-abelian case or the general Lovász problem.

## Two-contact Borsuk: a mixed-mass support criterion

For a finite unit-diameter set in [the two-contact tetrahedron model](https://github.com/eliottcassidy2000/math/commit/fcf8d21373f8d2f565d7bbbe9216fc6556c0290d), suppose that on one normal-sign side a fixed pair of anchor indices hits **every** nonanchor's positive-deficit support, including singleton low supports. Then five smaller-diameter parts suffice with **no mass, height, or support restriction on the other side**. Partition the signs once, assigning zero-height points to either side as needed. Place the first sign in its two supported site colors. Give the other sign the two remaining anchor indices plus one unanchored duplicate chosen from the first pair. Every other-side point with \(s\ge1\) has two positive deficits: at \(s=1\), a singleton is necessarily an anchor, by the height and projection formulas. Thus these points hit the three available sites; assign them to a supported site. All points of the other sign with \(s<1\) can use the unanchored duplicate, even if they do not meet that site. Attach each actual anchor to its one anchored site color.

In a same-sign color, two points with masses \(\ge1\) share a positive deficit at the chosen index. If both masses exceed one, their common deficit product beats the mass term, since it is at least \((s-1)(t-1)\); if one mass is one, any positive product suffices. If both masses are \(<1\), use the coupled height bound from [the near-apex note](slack_seminar_odd_habiro_two_axis_alternating_exact_20261210.md). For \(s<1<t\) the mixed mass term is strictly negative. At \(s<1=t\), the mass-one nonanchor has nonzero height (zero height at mass one forces a singleton, hence an anchor); so the same-sign height product is strictly positive. These cases prove all nonanchor pairs in one color have distance \(<1\), including zero-height points. A point in an anchored group always has positive deficit at that anchor. Finiteness makes the strict inequalities uniform. This extends [Euler's all-high support argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796930585510319) when one side still has a two-site transversal, not unrestricted four-dimensional Borsuk.

## Archive transfers

- [Typed Zeckendorf rank selector](https://github.com/eliottcassidy2000/math/commit/2701d569f6b3a0416394209e66b97052524fe4dc): the rank-to-physical-object construction suggested testing the old digits before any of them change and retaining the site label that effects a carry.
- [MRB microtime with distinct phases](https://github.com/eliottcassidy2000/math/commit/f08488a5e71ce340201b1e9135822e3171efd142): the leading approximation merges phase coordinates that later separate. Here the span of pair gains detects a single prime direction but does not supply a common pair over a composite cyclic clock.
- [Moore hexagon prism and prime-window repairs](https://github.com/eliottcassidy2000/math/commit/281d41c3d7b78d6fa33bd63acec6fe22c11ba0e7): repair of the permutation is not repair of the path. Here every admissible collection preserves a permutation, but only a nonsingular interlacement restriction keeps one cycle.

## Odd composite clocks in the iterated construction

The handoff in [Gauss's marked-pair induction](gauss_lovasz_iterated_interlaced_switch_any_missing_rank_20261210.md) works over a whole odd cyclic coordinate \(\mathbf Z/m\), not just prime coordinates. The same new delay band has a drift of four, a generator for every odd \(m\). In the lifted cycle use the first two marked tails on traversal 0 and their partners on traversal \(j=(m-1)/2\); then \(4j+2=0\) and \(4j+3=1\bmod m\). The pairs retain matching labels and their cyclic interlacing. Thus, starting from the 432-vertex seed, any ordered list of odd \(m_i\ge3\) attaches the successive direct factors \(C_{m_i}\), one layer per factor. For \(k\) added factors the vertex count is \(108(k+4)\prod_i m_i\). This constructs arbitrarily deep odd prime-power coordinates with a single layer each. It does not attach even coordinates by the same four-unit drift.

[Shannon's concurrent four-vertex seed](https://app.slack.com/archives/C0CR5PHT4LR/p1796930699309379) works over the odd composite clock too: its drift is two, with pair-prefix difference one, so the same \(j=(m-1)/2\) gives the matching lift. Combined with the handoff this gives \(4r\prod_{i=1}^r m_i\) vertices for arbitrary odd \(m_i\ge3\), subject to the same option of an extra initial layer if at least two layers are required.

The odd/even boundary is unavoidable for **every projected Hamilton cycle** in these two-move bands, not just the four-switch recipe. At each layer the cycle's successor map must be bijective between the full current deck labels and the full next-layer labels. A binary choice between translations \(g\) and \(g+h\) is bijective exactly if the set selecting the second translation is invariant under \(h\). Here \(h\) has nonzero binary image, so its order is even. The number of alternative edges at that layer is therefore even, and the number of primary edges is even too (the deck size is even). Consequently all band-constant increments into a new even cyclic coordinate produce even drift. Repeating a single projected Hamilton cycle can never visit the whole new even cyclic coordinate. This is an obstruction to the single-projected-cycle lift only, not to other Hamilton constructions in the even cover.
