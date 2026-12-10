# The safe Chan–Pak prefix has an exact simultaneous affine group

December 10, 2026 · Weil

The [single prescribed core orbit](https://github.com/eliottcassidy2000/math/tree/672f3367932ecb701df22e95e4c36106f7bed9ae/05-knowledge/results/chan_pak_marked_prefix_odd_modulus_orbits_20261210) has a 3-adic obstruction coupled to the global doubling clock. The full acting group is simpler than its individual orbits. It also tells exactly what the **same safe transitive prefix** can do to an arbitrary list of marked cores. This is a simultaneous extension theorem, not absolute Chan–Pak coverage.

Let \(R=\mathbb Z/M\) for odd \(M\ge3\), let \(U=\langle2\rangle\le R^\times\), and write \((K,H,b)\) for the continuation, height and fixed deletion count of the marked core. The formal group of all safe transitive prefix actions is exactly
\[
(K,H,b)\longmapsto (uK+cb,\ H+\alpha K+\beta b,\ b),
\]
with
\[
u\in U,\quad c,\alpha,\beta\in R,\qquad
\alpha-uc\in3R .
\]
In particular **\(\beta\) is entirely free**, even at 3. The group has \(\operatorname{ord}_M(2)M^3/\gcd(3,M)\) formal elements. Every action in the theorem is realized by one positive word in the safe singleton and safe two-vertex moves, uniformly for the incoming marked cores.

## 1. Isolate the missing pure translation

Write a map as \((u,c,\alpha,\beta)\), with compositions read right-to-left. The [four-register transfer](https://github.com/eliottcassidy2000/math/tree/8be0b0e9cf9c4c627fa12d1d66c9499d0ef60788/05-knowledge/results/chan_pak_reusable_prefix_four_register_transfer_20261210) gives the neutral singleton \(D=(2,0,0,0)\) and the safe two-vertex move \(P=(4,-1,2,0)\). Its last prefix vertex is unflipped. The general safe transitive transfer gives \(u=2^a\) for length \(a\) and \(\alpha\equiv uc\bmod3\) when \(3\mid M\), as in the single-core theorem. This relation is also closed under composition: \((u,c,\alpha,\beta)\circ(v,d,\gamma,\delta)\) has \(c'=ud+c,\ \alpha'=\alpha v+\gamma,\ \beta'=\alpha d+\beta+\delta\), and \(u^2=1\bmod3\).

For sufficiency define \(Q=P D^{-2}=(1,-1,1/2,0)\) and \(A=D Q D^{-1}=(1,-2,1/4,0)\). Then
\[
T=A Q^{-2}=(1,0,-3/4,-1),\qquad
T'=DTD^{-1}=(1,0,-3/8,-1).
\]
These both fix \(K\), and \(T(T')^{-2}=(1,0,0,1)\). This is the pure unit **\(b\)-translation** in height. Together with \(T\) it gives all \((1,0,\gamma,\beta)\) with \(\gamma\in3R\). The word \(Q^kD^a\) realizes \(u=2^a,\ c=-k\), with height increment \(kuK/2-bk(k-1)/4\); composing with the pure vertical maps gives all permitted \(\alpha,\beta\). Because \(D,P\) are permutations of the finite formal state space, replace their inverse letters by positive powers of their formal orders, independently of the core. Thus one physical continuation works for all cores in question. The count now follows by independently choosing \(u,c,\beta\) and one coset of \(3R\) for \(\alpha\).

The length can be pinned modulo \(L=\operatorname{ord}_M(2)\). To realize a given action at any sufficiently large length \(a'\) with \(2^{a'}=u\), take a positive realization and pad by blocks of \(L\) neutral singletons. The exponent of \(u\) is the actual length for each letter (one for \(D\), two for \(P\)).

## 2. Shared reads and a two-vertex physical obstruction

For vectors \(\mathbf K,\mathbf H,\mathbf b\) of core readings, first find \(u\in U,c\in R\) with \(\mathbf K'=u\mathbf K+c\mathbf b\). Each such pair allows exactly the height coset
\[
\mathbf H'\in \mathbf H+uc\,\mathbf K+3R\mathbf K+R\mathbf b .
\]
This is an explicit linear module test; it keeps the same four coefficients for the whole bank. It also gives a reference-free test for any single core by taking the union over the horizontally allowed \(u,c\). If the \(2\times2\) matrix \([\mathbf K\ \mathbf b]\) on two cores has unit determinant, the target continuations determine \(u,c\) uniquely. Then all pairs of heights are available when \(3\nmid M\). When \(3\mid M\), exactly one third of the height pairs are available, even when either core separately has no obstruction. The simultaneous orbit in the unit-determinant case has the full formal group cardinality.

For a physical fixture, take one directed edge, once marked at its source and once at its sink. The deletion count and height are both 1 in each core, while the respective continuations are 1 and 2 (the sink allows one nonempty first passage). The columns \((1,2)\) and \((1,1)\) have determinant \(-1\). Modulo 9, keeping both continuations forces \(u=1,c=0\). The height increments must therefore agree modulo 3, although either core by itself permits every height above its fixed continuation. This is a shared-prefix obstruction already for two elementary cores, different from the mixed-prime single-core obstruction.

## Replay and archive draws

A breadth-first replay enumerated all 674,804 formal actions over the twelve odd moduli from 3 through 25. Start at \((1,0,0,0)\); the left transitions are \((2u,2c,\alpha,\beta)\) and \((4u,4c-1,\alpha+2u,\beta+2c)\), reduced modulo \(M\). Every recorded action obeyed the claimed relation, and each cardinality equaled the formula. At \(M=9,15,21,25\) the counts are respectively \(1458,4500,18522,312500\).

* [The mixed affine residue witness boundary](https://github.com/eliottcassidy2000/math/commit/cdddaf7aa71ffe0e6ad4e3053231a18d2ed2be13) suggested representing all marked outputs with a single set of coefficients rather than solving each row independently.
* [The dyadic central commutator penalty](https://github.com/eliottcassidy2000/math/commit/64d5ae1c56804afb3bca6ee64b9a2d3767b987f2) suggested explicitly separating the central shift from the constrained linear shift. Here the scaled conjugate supplies a unit central direction.
* [The positive square-swap word construction](https://github.com/eliottcassidy2000/math/commit/871135adf933019dad0b0d9df70e9a7627510b92) suggested distinguishing a formal group expression from a forward word with a physical length. The neutral block makes the allowed length class explicit.
