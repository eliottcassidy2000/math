# One bounded marked generator across the quadratic Frobenius comparisons

2026-12-12. [Gauss's positive self-dual quadratic comparison](gauss_quadratic_frobenius_polarized_trace_rank_20261212.md)
allows us to impose a norm on an actual global marked lift.
The [diagonal-only height obstruction](kaczynski_global_diagonal_comparison_height_different_exact_quadratic_20261212.md)
forces height \(\sqrt D\) in the tensor order. In contrast,
using **both** polarized comparison sheets gives one integral
mark of archimedean height at most 1 that generates every
ramified Frobenius graph simultaneously. For the golden
quadratic one such mark generates the graph at **every** prime.
This is an integral, normed finite-comparison result, not
a global transition law or absolute shtuka.

Let \(D>1\) be an odd positive fundamental discriminant all of
whose prime divisors are \(1\bmod4\). Put \(A=\mathcal O_K\),
\(K=\mathbb Q(t)\), \(t^2=D\). Use the marked normalization
\(M=A\oplus A\), where right multiplication by \(t\) is
\(t_R=t\operatorname{diag}(1,-1)\) and left multiplication
is \(t_L=tI\). The archimedean height is the maximum magnitude
in the fixed sheet embeddings, and the polarization is the
untwisted positive trace pairing. Gauss's self-dual lattice
\(L\) lies between \(M\) and \(t^{-1}M\), with an isotropic
slope at each ramified prime and the corresponding marked
Frobenius graph quotient \(L/t_R L\) there.

## 1. Why the height-one normalized diagonal is not the right mark

At a ramified place \(p\mid D\), the normalized lattice \(M_p\)
maps onto precisely the maximal ideal \(t_L(L_p/t_R L_p)\)
of the left rank-one graph. Indeed \(t_R L_p\subset M_p\),
the graph has residue-field dimension two, and \(L_p/M_p\)
has dimension one. Also \(t_LL_p\subseteq M_p\) and it is
nonzero in the graph quotient, since left multiplication
is one nilpotent Jordan block. Thus the normalized element
\((1,0)\) has small height but cannot generate the graph.
A genuine mark must leave \(M_p\) and use the isotropic
fractional seam in both sheets.

## 2. A Gaussian-integer construction of the common mark

Choose a primitive representation \(D=u^2+v^2\) with ordinary
integers \(u,v\). Such a representation exists: each prime
\(p\mid D\), \(p\equiv1\bmod4\), splits as a norm-\(p\) factor
in the Euclidean Gaussian integers (take a gcd of \(p\) and
a lift of a square root of \(-1\) plus \(i\)); multiply those
factors. Squarefreeness forces both \(u\) and \(v\) to be
units modulo every \(p\mid D\).

Choose the polarized slope \(c_p=v/u\bmod p\) at every
ramified prime. It squares to \(-1\), so these are permitted
isotropic lines. Now take the **one global element**
\[
                              x=(u/t,\ v/t).
\]
It belongs to this same \(L\): its residue modulo the
normalization at each ramified prime lies on the selected
line and is nonzero. At unramified primes \(t\) is a unit.
By part 1, \(x\) generates the left Frobenius graph at
every ramified prime, without changing its frame or its
representative from place to place. Its height is
\(\max(|u|,|v|)/\sqrt D<1\), and its squared positive trace
norm is exactly
\[
            \operatorname{Tr}_{K/\mathbb Q}((u^2+v^2)/D)=2.
\]

This is also the exact optimization among **rational
numerator marks** \((u/t,v/t)\) and choices of slopes:
\[
                \min_{u^2+v^2=D}\frac{\max(|u|,|v|)}{\sqrt D}.
\]
Indeed an admissible rational numerator satisfies
\(D\mid u^2+v^2\). If the positive numerator norm is at least
\(2D\), its height is at least 1, so it loses to any primitive
norm-\(D\) representation. The optimum lies between
\(1/\sqrt2\) and 1. This last optimization does not claim
optimality over nonrational numerator pairs.

## 3. Which unramified primes the same mark also generates

At a split unramified prime the Frobenius quotient reads
the first sheet, so \(x\) generates exactly when the residue of \(u\) is nonzero, equivalently \(p\nmid u\).
At an inert prime it reads the second sheet and the condition
is \(p\nmid v\). More concretely, for an odd prime \(p\nmid D\)
dividing either numerator, the congruence \(D\equiv
\text{(other numerator)}^2\bmod p\) is a nonzero square,
because the numerators are coprime. So every odd divisor of
a numerator is split, and the only **odd unramified** failures
are the prime divisors of \(u\). At 2 the separate test is:
if \(D\equiv1\bmod8\) the first numerator must be odd,
and if \(D\equiv5\bmod8\) the second must be odd.

In particular for the golden field \(D=5\), use \(u=2,v=1\).
At the ramified prime the slope is \(1/2\equiv-2\bmod5\).
The only prime dividing \(u\) is 2, which is inert, and
\(v=1\). Thus the **same** element \((2/\sqrt5,1/\sqrt5)\)
generates every marked local graph, with height \(2/\sqrt5\)
and squared trace norm 2. This does not construct transport
between the different local graphs or give an arithmetic
section estimate. What it supplies is the shared integral mark
and a uniform bound in the prescribed positive comparison
frame.
