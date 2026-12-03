# Pollock's five tetrahedra and the eight-to-seven octahedral repair

**Every \(2^k+1\) and every \(7(2^k+1)\), for integer \(k\ge0\), is a sum of at most seven positive octahedral numbers.** The constructions cover both infinite families across the gap between the finite computations and the analytic tail for arbitrary integers. For \(k\equiv3\pmod6\) the seven-times height needs at most six. For the unscaled family there is also a proof by 36 exponent classes, and the sevenfold family has direct constructions for every multiple-of-three exponent. [Complete exponent proof and replay](PORTS.md) · [Periodic constructions](DYADIC.md) · [Six summands](UPPER.md)

## Where the two universal bounds now stand

| Problem | Every positive height through | Theorem at large heights |
| --- | ---: | --- |
| Five tetrahedral | 69,844,417,560,400,060 | Outside \(O_\epsilon(X^{5/6+\epsilon})\) exceptions in \([X,2X]\), each height has \(\gg X^{2/3}\) representations even with five distinct rows in prescribed disjoint index intervals. |
| Seven octahedral | 61,078,740,584,301,471,607,393,545,586,439,071,551 | Every \(N>\exp(964520)\) has seven positive rows. The classes \(0,\pm1\pmod5\) already work above \(\exp(918020)\). |

For tetrahedra the singular series and the real density have positive uniform lower bounds at **every** target in the proof. What is still needed for a universal five-term tail is control of the error at individual heights. For octahedra the preceding universal analytic cutoff was \(\exp(4927520)\). One can now switch the ternary quadratic form after fixing the singleton to handle the two difficult residue classes. No height requiring eight octahedral numbers is known from this work. [Finite intervals and exact replays](LOWER.md) · [Five-tetrahedral proof and remaining estimate](FIVE.md) · [Seven-octahedral proof and dependencies](UPPER.md)

## How an eight-row diagram can change

* Every eight-tuple of **equal** octahedral indices admits an explicit repair into at most seven. A table of 33 affine identities covers every residue class modulo 2160 and supplies the new indices. A sign in the centered tetrahedral cubic forbids any corresponding fixed affine rule with fewer outputs on an unbounded progression. [Identities, proof and constructive command](AXES.md)
* For a proportion tending to one of ordered eight-tuples with indices in \([P,2P]\), **any three designated input rows** can stay while the remaining five are replaced by four. The analogous six-to-five tetrahedral repair can keep any one marked row for a proportion tending to one of inputs. The quantifier here concerns diagrams, so a highly exceptional height can escape this argument. [Proof and obstruction to keeping four rows](REPAIR.md)
* A different 8-to-7 construction applies to the height of any input above the new analytic cutoff. It uses one singleton and three positive pairs and may replace all eight original rows. The neighboring packets also give intervals of permitted large anchors and seven-term constructions on arithmetic subprogressions that require a composite scale within the prescribed chart. [Universal repair](UPPER.md) · [Consecutive anchors](../pollock_adaptive_anchor_affine_ceiling_20261203/README.md) · [Composite scales](../pollock_composite_scale_seven_20261203/README.md)

## Two heights with a common tetrahedron

**PROVED.** Write \(F(x)=(x^3-x)/6\) for the tetrahedron of centered index \(x\). For every integer \(t\ge1\) set
\[
 P(t)=\frac{539t^3-287t^2+232t-16}{2}.
\]
The following centered indices sum under \(F\) to the respective heights and share the first index.

| Height | Five centered indices |
| --- | --- |
| \(P(t)\) | \(7t+3,5t-2,5t,8t-4,8t-2\) |
| \(7P(t)\) | \(7t+3,14t-6,14t-6,14t-4,14t+5\) |

Direct polynomial expansion proves both assertions. The cubic numerator is irreducible over the rationals, since it has no root modulo 19 and keeps degree three there. A prime value occurs at \(t=100000000000000000251\). Both resulting heights lie inside the open interval between the universal octahedral bounds, and for both the checker gives seven explicit octahedral rows as well as the five tetrahedra. It proves primality by Pocklington's criterion. Infinitely many prime values of this cubic remain an open question. [Prime certificate and all four diagrams](paired_check.py)

**PROVED for a density-one subset of primes.** Almost every prime \(p\in[X,2X]\) has a common marked index across *ten* five-row representations, one for each choice of target \(p,7p\) and each of the five Platonic sequences. In fact almost every candidate mark in a fixed interval works, in the precise quantitative sense in the proof. Within one solid the two heights share the marked row; across different solids the same index can give different sizes. The proof uses Hua's four-value density result and an upper-bound sieve. The checker exhibits all ten representations at \(p=100000379\), mark 126. [Theorem and example](FIVE.md)

## The geometric link and its limit

Put \(T(a)=a(a+1)(a+2)/6\) and \(O(a)=(2a^3+a)/3\). The three numbers
\[
 1+8O(a)-O(2a),\qquad 8T(a)-T(2a),\qquad O(a+1)-O(a)
\]
are exactly the odd leg, even leg and hypotenuse of the primitive triple \((2a+1,\,2a(a+1),\,2a(a+1)+1)\). The odd leg supplies the spectral parameter for the diameter-two Moore candidate \(d=a(a+1)+1\). The spectral divisibility test leaves \(a=1,2,7\), giving degrees 3, 7 and 57. Petersen and Hoffman–Singleton realize the first two; existence in degree 57 remains open. Fixing degree two instead makes the odd polygons \(C_{2D+1}\) Moore graphs in every diameter \(D\). The ordinary polygonal sequence varies its number of sides at fixed polynomial degree, whereas successive summation raises the simplex dimension. [Triple identities, covers and explicit degree test](AXES.md)

The tetrahedron is self-dual, and the other four solids form two face–vertex dual pairs. In either dual pair, preserving both solid totals under a row edit also preserves the sum of the indices. Convexity then prevents compressing eight equal indices while preserving both totals, even when the single-solid repair exists. Graph coverings give an independent test: among Platonic skeletons covering a diameter-two Moore graph of degree at least three, the dodecahedral antipodal cover of Petersen is the only possibility. [Dual constraints and their proofs](AXES.md)

Passing from \(p\) to \(7p\) on an odd leg maps the Moore degree to \(49d-36\). At \(p=5\), both 5 and 35 occur as tournament Hamiltonian path counts, while the two corresponding degrees are 7 and 307 and the latter is spectrally excluded. This distinguishes the predicates the same scalar parameter can encode. The additive theorems here do not settle Chan–Pak. [Explicit tournaments and counts](AXES.md) · [Chan–Pak generator reduction](../moore_chanpak_pollock_sign_axes_20261203/README.md)

There is also a constructive three-to-five link. For the primitive triple \((A,B,C)\) on this ray, the move from \((2C^2,C^2,C^2)\) to \((2C^2,A^2,A^2,B^2-AC,B^2+AC)\) keeps the marked index and both the first and third index moments. Scaling by two gives positive rows for every triple in the ray. The very same move preserves centered tetrahedral, cube and octahedral heights. The square-moment difference gives the exact changes in the other two solids. [Three-to-five proof](AXES.md) · [Rank-five precursor](../rank_five_pollock_refinement_20261130/README.md)

Finally, for every \(k\ge2\) both scalar targets in the octahedral theorem also occur as Hamiltonian path counts in tournaments. For \(2^k+1\), reverse the first-to-last arc on a chain of \(k+2\) vertices. One path avoids that arc; a path using it is specified uniquely by assigning each interior vertex to the part before or after it, in increasing order on each side. For the sevenfold height apply the repository's four-reversal tournament theorem. This gives an infinite common set of heights. A conversion of a specific octahedral decomposition into a prescribed switch witness would require additional data. The distinction already matters at \(k=1\): the scalar 21 has a seven-octahedral representation and is excluded as a tournament height. [Four-reversal construction](../septuple_two_edit_growth_20261202/FOUR.md) · [THM-1370, all-order exclusion of 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
