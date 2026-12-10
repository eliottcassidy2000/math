# Fixed-orientation three-cycle switches have no bounded Hamilton witness

**Theorem.** For every \(g\ge2\) there is a strongly connected directed graph on \(3g\) vertices, of in-degree and out-degree two, whose Hamilton cycles are a base cycle \(C\) and its full switch across \(g\) disjoint three-cycles of outgoing labels. No nonempty proper subset of the switches preserves a Hamilton cycle. More precisely, a subset with circular binary indicator \(e_0,\ldots,e_{g-1}\) yields exactly
\[
 1+\#\{i:e_{i-1}\ne e_i\}
\]
circuits. The result is for one specified cyclic alternative per switch, not for both orientations with signed weights.

In particular, in a voltage lift over \(\mathbb Z/p\) for any prime \(p\), the available Hamilton drift may escape the base subgroup **only after switching all \(g\) labels**. There is no extension of the [two-transposition witness theorem](https://github.com/eliottcassidy2000/math/commit/cdc59e78e76c576cc61108041c0aecde286fd9ab) to such three-cycle switches with a uniform constant replacing two. This is a barrier to a post-tour strategy for [Lovász](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture), not a counterexample to Lovász or a claim about every Cayley-layer switch menu.

## Explicit graph

Use vertices \(b_i,c_i,s_i\) with indices modulo \(g\). In the base successor \(C\), the cyclic order is
\[
 b_0,c_0,s_0,b_1,c_1,s_1,\ldots,b_{g-1},c_{g-1},s_{g-1}.
\]
Switch \(i\) permutes the tails by \(\sigma_i=(s_i\,b_i\,c_{i+1})\), giving successors \(C\circ\sigma_i\) on its three tails. These triples are disjoint. In the full alternative \(F=C\circ\prod_i\sigma_i\), the successors are
\[
 s_i\mapsto c_i,\qquad b_i\mapsto s_{i+1},\qquad c_i\mapsto b_i.
\]
Thus \(F\) itself is Hamilton. Take as the graph all edges of \(C\) and \(F\); all arcs at each tail are distinct, and the two permutations give in-degree and out-degree two.

Every spanning directed cycle cover of this graph is a choice of a whole switch on each triple. To see this, compose its successor bijection on the left with \(C^{-1}\). The resulting bijection sends each tail either to itself or to its cyclic successor within its \(\sigma_i\)-triple. If one tail uses its alternative then the next tail cannot use its identity, forcing all three. Thus the classification below counts **all** directed cycle covers, not merely a restrictive selection of moves.

## Split each marked tail, then count exactly

Before identifying tails, take a cyclic concatenation of blocks with orders \(a_i,b_i,c_i,d_i\). In block \(i\) the possible transpositions are \((a_i,c_i)\) and \((b_i,d_i)\). Identify the consecutive pair \(d_i,a_{i+1}\), keeping the first and suppressing the second in the successor permutation. The corresponding remaining vertex is \(s_i\).

More explicitly, when switch \(i\) is selected, use the two split transpositions \((d_i,b_i)\) and \((a_{i+1},c_{i+1})\). The successor of \(b_i\) becomes \(a_{i+1}\), whose successor is the old successor of \(c_{i+1}\). Suppress \(a_{i+1}\) by replacing these two edges with their concatenation. The remaining successors are exactly those prescribed by the three-cycle on \(s_i,b_i,c_{i+1}\). When the switch is not selected, the two consecutive copies are already consecutive in the successor cycle and suppression returns the base edges. The suppressed vertices cannot form a separate component: each successor is an unsuppressed vertex. Thus no circuit is gained or lost in passing between the split and identified graphs.

In block \(i\) the two crossing transpositions are now present with indicators \(e_{i-1}\) and \(e_i\). The path entering at \(a_i\) always exits to \(a_{i+1}\). With both or neither present it visits all four vertices. With exactly one present it leaves a single two-cycle in that block. The blocks share no internal arcs, so the entrance-to-exit paths make one global circuit and the two-cycles add exactly one per change of bit. This proves the formula, including when \(g=2\). It also gives the distribution: there are \(2\binom g{2j}\) cycle covers with \(1+2j\) circuits, and none with an even number of circuits.

## Voltage and scope

Assign the \(C\)-arcs voltage zero and exactly one \(F\)-arc voltage one in \(\mathbb Z/p\), with all other \(F\)-arcs zero. The base Hamilton cycle has drift zero and the full alternative has drift one. Repeating the latter in the voltage lift visits every deck value and gives a Hamilton cycle there. Every proper nonempty switch set fails already at the quotient cycle condition, so no bounded subset finds that escape.

The fixed orientation matters. For an isolated triple the cyclic order inherited from \(C\) determines which orientation preserves one circuit: use the same orientation as that induced cyclic order, making the return its square; the reverse orientation makes the return the identity, splitting into three. If both orientations are legal and opposite switch choices carry opposite voltage increments, the good orientation of each switch already supplies its generator. The example does not exclude small witnesses under that stronger hypothesis. The constructed base has not been assumed vertex-transitive or a Cayley-layer quotient.

## Exact replay

The following exhaustive check for \(2\le g\le12\) compares the full circuit formula with the actual graph. It is not required for the symbolic proof.

~~~js
for (let g=2; g<=12; g++) {
  const b=i=>3*(i%g), c=i=>b(i)+1, s=i=>b(i)+2;
  const C=v=>(v+1)%(3*g);
  for (let mask=0; mask<(1<<g); mask++) {
    const P=Array.from({length:3*g},(_,v)=>C(v));
    let changes=0;
    for (let i=0;i<g;i++) {
      const e=mask>>i&1;
      changes+=e^(mask>>((i+g-1)%g)&1);
      if (e) {
        P[s(i)]=C(b(i));
        P[b(i)]=C(c(i+1));
        P[c(i+1)]=C(s(i));
      }
    }
    const seen=new Set(); let circuits=0;
    for(let v=0;v<3*g;v++) if(!seen.has(v)) {
      circuits++;
      for(let w=v;!seen.has(w);w=P[w])seen.add(w);
    }
    if(circuits!==1+changes)throw Error(JSON.stringify({g,mask,circuits,changes}));
  }
}
~~~

## Archival transfers

* [March's dihedral tournament chord decomposition](https://github.com/eliottcassidy2000/math/commit/f7a3a3cf9756721ce1fded3894deeb71eb14180f) suggested separating chord positions from orientation marks. The split copies let both be tracked rather than collapsing three-cycles to unoriented pairs.
* [July's Ryser monodromy audit](https://github.com/eliottcassidy2000/math/commit/f3c7420e4af53e9a1182c94caf337bc54f0cebb3) tested whether local information controls loop behavior. Here every changed boundary condition has a local circuit count, yet only the full ring switch can realize the new drift.
* [November's one-apex chain semigroup audit](https://github.com/eliottcassidy2000/math/commit/8b1398bae9580208bc3d962b932357b15ddea603) suggested keeping an entry-to-exit state for each block and separately tracking sealed components. Its chain coverage conjectures were not needed here.

The seminar's rooted reciprocity forest and critical-prefix tests motivated asking where the earlier local test stops being complete. Here splitting one switch into two independent transpositions changes the permitted move, and the resulting coupling is exactly the cyclic transition obstruction.
