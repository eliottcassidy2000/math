# A four-type contact language with an exact all-width physical +2 rule

Extend the [unbounded binary prefix](https://github.com/eliottcassidy2000/math/commit/84637d6d541ecd89dae1200e882c9ac0e6a28ec1) by allowing each prefix port to see singleton 8 as well as the fused 0/1 contact. Every new port still beats 3 and every later port, and loses to 4. The four types are:
```
type   beats among 0,1,3,4,8
 A     3
 B     0,1,3
 C     3,8
 D     0,1,3,8
```
For this fixed seed and alphabet, the words preserving the literal +2 for **every** choice of transitive widths at all ports are exactly
```
(A|B)*   or   B(B|D)*(A|B)*   or   C(C|D)*(A|B)* .
```
In particular an arbitrarily long C/D band beginning with C can be chosen independently before the previous binary word. CDAB gives 432965→432967 at singleton widths, and 2037339→2037341 when its first port doubles. The bridge from four letters back to two is an explicit path condition, not a symmetry guess.

## Exact signed identity

With the old run variables x_1,...,x_5, fuse the switched arc as before. For each gap keep the first allowed and last allowed sets of new types; for a nonempty old subsequence the new selection need only satisfy its first gate. Use one formal variable for each such pair of gates, recording a nonempty ascending prefix selection. The gap has either the permitted empty selection (coefficient 1), and/or that nonempty variable. The 24 fused orders and five gap products give the exact signed polynomial before requiring new ports to occur:
```
2 x_1 x_2 x_3 x_4 x_5 (1+X)(1+Y),
X: first A or C, last C or D;
Y: first A or B, last unrestricted.
```
The replay verifies the four terms and all zero cancellations using only integers, independent of new word length. Substitute the appropriate selection polynomials for X,Y and discard monomials missing a new port. A variable may occur twice when the same port lies in both selections. Thus the mechanism is two possible separated visits, and the all-width property holds exactly when there is one complete assignment of each port to one visit and no overlapping complete assignment. After a transitive expansion the all-single-visit assignment contributes 2, and every overlapping complete assignment contributes positively if the repeated ports have width at least two. There are no negative terms in this signed polynomial.

## Read the language from the first and last contacts

If the word starts in A/B, then Y can contain the entire word. If any nonempty X is allowed, one may use it on top of that Y and there is an overlapping complete assignment. Conversely if X is empty there is just the full Y. A nonempty X exists exactly when an A/C occurs at or before the last C/D. Thus with a C/D present one needs a B/D sequence before the last C/D, starting in B, followed by an arbitrary A/B suffix. Without a C/D, any A/B word works (including the empty word).

If the word starts in C/D, the first symbol cannot belong to Y. It must start X, so it must be C; otherwise the change is zero for all positive widths. Starting with C, if any A/B occurs before the last C/D, let X take all positions through that last C/D and Y take all positions from the first A/B onward. This is a complete overlapping assignment, defeating stationary +2. If all C/D precede all A/B, the first band is forced entirely into X (it precedes every possible start of Y). The second band is forced into Y (it follows every possible end of X). The assignment is unique, with no overlap.

Thus the exact limitation is where the two visitors may meet, not a bound on how many vertices can be used. The two bands give a second contact layer whose unsigned read has yet to be decoded against an absolute target.
