# Erdős #25: Price only the uncovered part of a divisor face

**PROVED, restricted natural-density theorem; strict improvement and sharp obstruction.** This localizes the [defect-star cover criterion](erdos25_divisor_face_defect_stars_erdos_20261211.md) behind a finite periodic guard. It does not assume that changing the guard commutes with the infinite-bank limit. The general [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

Take distinct moduli \(m_i\) with cylinders \(C_i=[a_i]_{m_i}\) in the profinite integers. Use finite arbitrary activations \(T_i\ge m_i\). Put \(V=\bigcup_i C_i\), \(H=\mu(V)\), and let \(U\) be the union of the activated integer rules. Fix \(M\ge1\) and \(B\ge0\). As in the previous note, a bad star consists of a center and \(B+1\) other rows compatible with it, with **distinct** GCD values not dividing \(M\). A face \(F=[r]_d\) of a row satisfies \(d\mid m_i\) and \(r\equiv a_i\bmod d\). Give every face a nonnegative weight, and require the sum over the union of incident faces of each bad star to be at least one.

For a periodic guard \(A\), a union of residues modulo any one finite \(Q\), let \(\kappa_A(M,B)\) be the infimum of \(\sum_F x_F\mu(F\setminus A)\) over such covers. Then
\[
 H\le\underline d(U)\le\overline d(U)
 \le H+\mu(A\setminus V)+(B+2)\kappa_A(M,B).
\]
If the infimum of the last two terms over finite guards and budgets is zero, \(U\) has natural density \(H\) and is approximable in upper natural density by finite unions of its actual rules. The avoider has natural and logarithmic density \(1-H\). In particular, if \(A\) is a finite union of genuine row cylinders, there is no guard penalty \(\mu(A\setminus V)\). The guard period does not multiply the limiting face price.

## 1. Fixed guard: a summable dominating bound, then the exact limit

For a face \(F=[r]_d\), put \(L=\operatorname{lcm}(d,Q)\). Let \(R\) be the number of residues of \(F\setminus A\) modulo \(L\), so its Haar mass is \(R/L\). The normalized number \(b_F(X)\) of integers in \(F\setminus A\) between \(d\) and \(X\) tends to \(R/L\) for this fixed face. If \(d>X\) it is zero. Otherwise \(L\le QX\) and the elementary count of \(R\) progressions gives
\[
 b_F(X)\le R(1/L+1/X)\le(1+Q)\mu(F\setminus A).
\]
Thus if the total relative cost is finite, dominated convergence for the series gives
\[
 \lim_{X\to\infty}\sum_F x_F b_F(X)=\sum_F x_F\mu(F\setminus A).
\]
A zero-cost face has no hits outside \(A\) at all. The cutoff \(d\le X\) is essential to the dominating inequality, and \(Q\) is held fixed inside this limit.

Delete rows whose total incident face weight is at least \(1/(B+2)\). Every bad star meets the deletion by its cover constraint. The remainder has bounded compatible GCD branching, at most \(\tau(M)+B+1\), and therefore finite actual-rule approximation by the [bounded-branching theorem](erdos25_bounded_gcd_branching_natural_density_erdos_20261211.md). Outside \(A\), any activated hit of a deleted row has at least \(1/(B+2)\) weight on mature faces: \(T_i\ge m_i\ge d\) for every such face. The preceding limit bounds the upper density of these hits by \((B+2)\sum_F x_F\mu(F\setminus A)\).

For the upper bound, cover \(U\) by the union of the retained hit set, all \(A\), and the deleted hits outside \(A\). The first two together have natural density equal to their Haar union, at most \(H+\mu(A\setminus V)\), by finite approximability for the retained bank. Lower density \(H\) is automatic from finite original prefixes. To prove finite approximation of \(U\), first approximate the retained bank, and separately cover the part of \(A\) that belongs to \(V\) by a finite collection of original rows up to arbitrarily small Haar error (monotone convergence). The difference between the periodic guard and the unactivated cylinders of the chosen finite guard approximation is periodic, and finite activations change no density. This pays \(\mu(A\setminus V)\) plus arbitrarily small additional error, and the deleted hits outside \(A\) already have the asserted bound.

The dual is the same finitely-supported star packing as before, with face capacities \(\mu(F\setminus A)\). The finite LP, clipping to \([0,1]\), coordinatewise limit, and Fatou apply even with zero capacities. In particular this use of the relative cost does not require an integral cover of the deleted rows.

## 2. Strict separation, where no finite guard contains any board row

Use the centered prime-matching boards with disjoint odd-prime supplies from the [absolute obstruction](erdos25_divisor_face_defect_stars_erdos_20261211.md#4-sharp-obstruction-tiny-haar-width-with-maximal-star-price). Reserve a separate odd-prime bank \(q_j\) with divergent reciprocal sum; one can reserve it before constructing disjoint board cells, using two disjoint divergent banks. Multiply each board modulus by \(2\). Add genuine centered rules of modulus \(2q_j\), with arbitrary finite admissible activations for all rules. All pairs between different boards, or between a board and these guard rows, have GCD \(2\).

The **absolute** price is exactly \(1/2\) for every \(M,B\). The even face pays all bad stars, giving the upper bound. For the lower bound choose \(B+2\) large boards untouched by the odd factors of \(M\), and use the half-turn star distribution of the absolute obstruction. Each star row has the same marginal as the ordinary board row, with its new factor 2. Put total weight \(1/[2(B+2)]\) on the star law of each chosen board. Face \(0\bmod2\) gets exactly its capacity \(1/2\); on a nontrivial board divisor \(d'\), the union of the \(B+2\) row marginals has mass at most \((B+2)/d'\). Faces of modulus \(2d'\) thus receive at most \(1/(2d')\), and odd faces have at least as much capacity. The modulus-one face is also feasible.

For the guard \(A_J=\bigcup_{j\le J}[0]_{2q_j}\), let \(c_J=\prod_{j\le J}(1-1/q_j)\). The even face now costs \(c_J/2\); its weight one still solves all star constraints. This is the **exact relative price**: scale the previous dual by \(c_J\). A face with even modulus \(2d'\) has residual capacity \(c_J/(2d')\), and an odd face with board divisor \(d'\) has capacity \((1+c_J)/(2d')\), by independence from the guard primes. The shared modulus-one and even faces satisfy these same formulas with \(d'=1\). This verifies dual feasibility.

Thus the absolute price never drops but the relative price goes to zero, since \(\sum_j1/q_j=\infty\). The Haar hit density is \(1/2\), even with arbitrary activations. More particularly each finite guard misses a positive Haar portion of **every** board row: CRT can avoid all of its finitely many guard primes conditional on any board modulus. This is not simple containment of each bad row in an early rule; it is finite approximation to a large periodic region by genuine rules. Direct comparison with the even integers also proves density in this fixture, which is meant to separate the two sufficient criteria.

## 3. What guards cannot fix: unanchored matching boards

The original odd-prime boards without the added factor 2 or the guard rows still give an obstruction after **any** finite periodic guard. Given \(A\) of period \(Q\) and \(M,B\), choose the \(B+2\) large boards used in the absolute dual to avoid all divisors of \(QM\) that are primes. Every nontrivial face touched by that dual has modulus coprime to \(Q\), so its residual capacity is exactly its absolute capacity times \(\mu(A^c)\). Scale the dual by \(\mu(A^c)\); the trivial face has exactly that residual capacity as well. Since the trivial face upper-bounds every relative optimum, this proves \(\kappa_A(M,B)=\mu(A^c)\). For this sparse bank the proposed upper-density bound is never better than 1: \(\mu(A\setminus V)\ge\mu(A)-H\), and \(B+2\ge1\).

This also gives an explicit prohibited interchange of limits. If \(A_J\) exhausts the original unanchored board bank, \(\lim_J \kappa_{A_J}(M,B)=1-H>0\). If one first replaces \(A_J\) by the full unactivated union \(V\) **in the costs**, every original row face then costs zero, so the formal limiting-cost LP gives zero. Such a substitution would give an empty argument for the unrestricted problem. The gap is exactly between taking a guard limit and taking the infimum over fractional covers; finite-period domination above makes no assertion about that interchange.

## Finite check of the limiting step's hypothesis

A seeded exact run (32-bit LCG seed 72451093; multipliers 1664525 and increment 1013904223) drew guard periods up to 22, face moduli up to 35, and arbitrary guard residues. For each face and guard, enumerate \(R\) modulo \(L\), and compare the actual mature count at \(X\in\{1,d,2d,23,75,L,2L+7\}\) after cross multiplication. All 5,250 cases of the dominating bound passed over 750 draws. The exact relative mass itself was **not** a finite-\(X\) bound in 364 checks (factor up to 5 in this run). This is why the limiting argument cannot simply inherit the uniform absolute-face inequality.
