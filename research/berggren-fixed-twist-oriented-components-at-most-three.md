# The fixed-twist Berggren tree has an exact local branching grammar

The [shared-edge resultant](https://github.com/eliottcassidy2000/math/blob/6d1dc270de41e46a8d4f2a75f0dd61491f332ab8/research/weil-berggren-shared-twist-edge-and-periodic-gilbreath-discriminants.md) and the [rank-zero child obstruction](https://github.com/eliottcassidy2000/math/blob/59690ce56f19e385742c818260867ca9f3777027/research/berggren-no-simultaneous-middle-and-outside-rational-orientation.md) can be composed without assuming a rational-height cutoff. Fix an arbitrary squarefree twist and retain the actual primitive Berggren parents whose normalized orientation lifts over Q. The induced subgraph of the Berggren tree has the following maximum component shapes:

- For d≠−3, only isolated vertices.
- For d=−3, a vertex can have a single retained middle child or **both** outside children, but never the middle and an outside child at once. Mere exclusion of such a mix at one parent does **not** rule out chains through multiple parents, and no bound on component diameter follows from it.

Thus the correct new structural consequence is an exact **local branching grammar**. Let S_d be the retained vertex set. For each vertex in S_d its outdegree is zero for d≠−3, and for d=−3 is in {0,1,2} with the only outdegree-two pattern the named outside pair. The local condition also constrains rejected parents: if both outside children lift, the middle fails, whether or not the parent lifts. Conversely the middle and outside patterns are logically independent of the parent test until the common-twist resultant is imposed.

## Proof and positive example

In the marked chart the two outside orientations are both G_+(m,n), so they pass or fail together. G_− for the middle cannot pass at the same primitive rational parent as G_+, even on d=−3, by the displayed rank-zero obstruction on s=(3/2)(t−1/t). The resultant theorem removes every parent–child edge at any other twist. The d=−3 shape of a single middle child actually occurs at the root t=2: 3Q(2)=9 and 3G_−(2)=81, whereas 3G_+(2)=369 is not a square. Its middle child has slope 5/2. At (m,n)=(5,2), the three homogeneous child reads multiplied by 3 are
```
 9(25+4)^2 ± 24·5·2(25−4) = 12609,2529.
```
Neither is square (112²=12544<12609<12769=113²; 50²=2500<2529<2601=51²). Since the original root has no parent, the root component is exactly one edge, with no missing sibling. This is a fully determined component, not a claim that all components have that size or that longer components have been excluded.
