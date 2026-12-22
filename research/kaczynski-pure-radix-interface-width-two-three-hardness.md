# Sharp interface-width threshold: two-port lifts versus ternary Boolean carry circuits

This complements [the carry charge quotient](https://github.com/eliottcassidy2000/math/commit/7466f913ff4a104c2c7d56d57a6bba6cf531c7b7) and [the seminar's width-two 2-SAT result](https://app.slack.com/archives/C0CR5PHT4LR/p1797966918724859). Fix any radix b>=2, simple directed graph of degree at most b+1, weights c*b^j, and the nonempty binary selected-circulation decision problem. Eligible mixed-weight gates are the full b-leg split/merge stars. Their connected components carry one activity variable each. Delete the gates and partition ordinary vertices into weak regions separately at each weight, including isolated port vertices. Interface width means the maximum number of *distinct gate components* incident to a region.

## Width two is polynomial

On each region enumerate the at most four activity assignments of its at most two incident components. For each word, solve the unit-capacity flow problem with its actual port demands, not only the aggregate charge. Every forbidden word is one clause with at most two literals. The regional edge sets are disjoint, so feasible local lifts assemble for any satisfying global assignment; the actual gate edges are fixed consistently within each component. All-off always has a null lift; test for a nonempty monochromatic directed cycle with gates excluded. To find a nonzero gate word otherwise solve the resulting 2-SAT with each activity variable pinned to 1 in turn. This proves a polynomial algorithm regardless of cycles in the variable–region incidence graph.

## Width three is NP-complete for every fixed radix

Use the [exact-cover compiler for the sharp degree threshold](https://github.com/eliottcassidy2000/math/commit/48d42e97a035db0ceb203def5aaf0075c3b727f7). Its only high-degree (>3) vertices are eligible b-leg carry stars. All other vertices are equal-weight routers/collectors of degree at most three, or degree-two connectors. Its hard instances have weights polynomially bounded and a single feedback edge. Transform them as follows.

1. Multiply every original weight by b (common scaling, so no circulation changes).
2. Replace each original edge u→v of weight W by a wire buffer: a new split S receives u→S of weight W; a new merge M sends M→v of weight W. Between S and M put b directed parallel *routes* of weight W/b. Use one direct edge S→M, and put one new private intermediate vertex on each of the other b−1 routes. The graph stays simple.
3. Each buffer has two eligible gates S,M, directly adjacent by the marked low-weight edge, hence in the same carry component. Local conservation forces its b routes and its two high-weight outer edges to be either all chosen or all absent. Thus there is a **bijection** between selected circulations before and after buffering, including the zero solution. Every intermediate node has degree two, gates have b+1, original vertices retain their old degrees, and all weights are still c*b^j.

After deleting all eligible gates, every original ordinary vertex is isolated because its incident edges now go only to buffer gates. Each has at most three incident gate components, since its original degree was at most three. Every new ordinary intermediate node has both its incidences to the same buffer component. If buffer gates join original gates, that can only merge components and decrease the width. Thus every ordinary monochromatic region is a single vertex, and width is at most 3. The transformation is linear-size for fixed b, preserves polynomial weight bounds, and preserves acyclicity after deleting the single high edge at the start of the old feedback-edge buffer. Membership in NP is immediate. Hardness of the original compiler therefore proves NP-completeness at width three.

This is stronger than merely allowing larger regional max-flow tests: **no nontrivial regional flow algorithm remains on the hard instances**. Each region is an isolated equal-weight port site. Its constraint is just a Boolean equality of sums of at most three bits. The nontrivial ternary relation is

    x = y + z,      x,y,z in {0,1},

with allowed tuples 000,101,110 (order x,y,z). Binary equality and a forced zero complete the isolated-site dictionary. Checked directly, width-two regions give only unary and binary clauses. The first ternary selector is the obstruction, not large internal region complexity.

### Separate direct Boolean perspective

Nonzero Boolean feasibility of x=y+z, equality, and zero constraints is already NP-hard, independently of the graph realization. From an exact-cover instance give each set a bit s and a master t. For each element, implement the sum of its containing-set bits being exactly t using a binary-tree of equalities x=y+z (the intermediate sums must remain Boolean). Add s+d_s=t for every input bit, with a private d_s, so t=0 forces the entire system off; all intermediate bits are then zero too. For t=1 the element equations say exactly one chosen set covers each element. A nonzero solution is therefore equivalent to an exact cover, with the master required on. This also explains how the ternary region can express conditional one-of-many choice without a large-arity constraint.

Scope matters: the hardness theorem concerns the weighted circulation relaxation with given directions and pure radix weights. It does not imply NP-hardness for an actually realizable two-port table J, nor any unproved separation of complexity classes. The width-two theorem applies to any genuine tournament instance that satisfies its hypotheses.

## Archive crossings

* [March 25 invariant hunt S339](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd) found the order-five 64 raw tilings were not determined by score, triangle count and Hamilton count. Named regional constraints are a different level of compression than global count invariants; their width has now acquired an exact complexity threshold in this relaxation.
* [Multi-clock prime-layer phase cut code](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) forces common marks across connected prime layers. The buffer uses one literal shared edge to keep split and merge in one gate component, not two independently assignable charts.
* [Ternary Golay 11-centroid global sign](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) distinguishes a single shared sign from independent local signs. The b routes in the wire buffer likewise have one activity bit despite their many edges.
