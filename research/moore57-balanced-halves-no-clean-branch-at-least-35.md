# An all-affected Moore half-fiber chart needs at least 35 mixed matchings

Every branch of a hypothetical degree-57 Moore graph is given an arbitrary balanced 28|28 marking. A matching that does not carry its two halves to the two halves, allowing a swap, is mixed. If **every branch is affected by a mixed matching, there must be at least 35 mixed matchings**. This improves the [all-affected bound of 34](https://github.com/eliottcassidy2000/math/blob/f315e11a62891b63449f4f241d2b00bb066c8c45/research/moore57-balanced-half-fibers-at-least-thirty-one-mixed.md). The universal bound with clean branches allowed is still 31. Existence of the Moore graph is not decided.

## Pay the trace locally, with a centered projector

If there are at most 34 mixed edges, their degree excess \(e=2|E|-57\) is at most 11. Each exceptional component (not an isolated edge) on v vertices uses at least v−2 excess, so 3≤v≤13 and the exceptional components use at most 33 vertices. There are therefore at least 12 isolated mixed pairs. Work with the [common leakage scalar and rational quadratic](https://github.com/eliottcassidy2000/math/blob/add238969a2c00e93b3a3b13740425bc43753c24/research/moore57-balanced-halves-31-mixed-matchings-global.md): for the compression A to the 57 sign lines, G=56I−A−A² commutes with A. The isolated pairs all see a common scalar g, since seams across their components are clean. On the rational g-eigenspace A has an irreducible quadratic of trace −1 per conjugate pair. Let P project onto the perpendicular of that eigenspace, and r=rank P. Since tr A=0, one has
\[
 57/2=\operatorname{tr}(P A)+r/2.
\]

The Gram G cannot connect distinct components of the mixed graph: off-diagonal Gram entries require a common mixed neighbor. Thus P decomposes by component and is zero on isolated pairs. For every exceptional component C, at least one g-eigenvector for G_C is furnished by the entries in C of a clean sign column from any isolated-pair vertex (use AG=GA). Thus with v=|C| and r_C=rank P_C, one has r_C≤v−1.

The principal matrix A_C has trace zero. Therefore use the *centered* projection \(P_C-(r_C/v)I\), not the raw projection, in the trace budget:
\[
 \operatorname{tr}(P_C A_C)
 \le \sqrt{r_C(v-r_C)(v-1)}.
\]
Indeed the two Frobenius norms are at most \(\sqrt{r_C-r_C^2/v}\) and \(\sqrt{v(v-1)}\), since the entries of A off its zero diagonal are at most one in absolute value. For 4≤v≤13 the following exact integer inequality gives a component charge:
\[
4r_C(v-r_C)(v-1)\le (5(v-2)-r_C)^2,
 \qquad
 \operatorname{tr}(P_C A_C)+r_C/2\le (5/2)(v-2).
\]
The right side before squaring is nonnegative for these parameters. The small bound can be checked by the full loop below.

There are two three-vertex cases. A triangle uses at least three excess and the centered trace bound gives charge at most 3. On a path a–z–b, G_C splits into the scalar at z and the two-tip block (only the two tips share a mixed neighbor). The clean sign column is nonzero in all three coordinates, so the center scalar is g and the tip block has a g eigenvalue. Reciprocity of leakage gives trace of the tip block equal to the center scalar g. Therefore the other tip eigenvalue is zero, P_C has rank one supported on the tips, and the trace charge is at most 1+1/2. This is within 5/2 times the path's one unit of excess.

Adding the charges gives 57/2≤(5/2)e≤55/2, impossible. Centering the projection is essential to this bound: a raw Frobenius estimate counts trace capacity even in directions that average to zero by the zero diagonal. It is a component-local argument like the [named-strip veto for the 26-cell coclique core](https://github.com/eliottcassidy2000/math/blob/8ebbd048039c8b425df7fef234a7abfde0e367e3/research/gauss-moore57-coclique-26-two-or-three-strip-veto.md), but uses a different carrier and does not restrict the surviving coclique cores.

~~~js
for(let v=4;v<=13;v++)for(let r=0;r<v;r++)
 if(4*r*(v-r)*(v-1)>(5*(v-2)-r)**2)throw Error([v,r]);
~~~
