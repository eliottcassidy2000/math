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

## 4. Every slope has a bounded free mark, but fixing the first sheet can be arbitrarily costly

[Gauss's \(D=65\) marked genus test](https://github.com/eliottcassidy2000/math/commit/f7700a67bd2836440eb9bc5e1b9f76199f5ff105)
shows that local isometries need not preserve the least norm over
a **fixed** first coordinate. The gap is not bounded as \(D\)
grows, even though **every** choice of slopes admits a free
norm-two generator.

First fix any global slope \(c\bmod D\) with \(c^2=-1\bmod D\).
The set
\[
         I_c=\{u+iv\in\mathbb Z[i]: v\equiv c u\bmod D\}
\]
is a Gaussian ideal: multiplying by \(i\) preserves the condition,
using \(c^2=-1\). Its index is \(D\). Euclidean principality gives
a generator \(u+iv\) of norm \(D\). Thus **every** Gauss lattice
has such a rational-numerator paired mark, not just an optimally
chosen lattice. Only the four Gaussian-unit translates of this
generator have numerator norm \(D\) for the given slope.

Now fix one prime \(p\equiv1\bmod4\), say \(p=5\), and let \(q\)
run over other primes \(1\bmod4\) tending to infinity. Put
\(D=pq\); these are odd fundamental discriminants. Choose a
norm-\(D\) generator \(u+iv\in I_c\) and fix the first coordinate
\(u/t\). Alter the slope by reversing its sign modulo \(p\)
but keeping its sign modulo \(q\); call the result \(c'\).
These two polarized lattices are isometric at every place by
local sign choices on the second sheet, fixing the first
projection. They still have the same local Frobenius quotient
requirements. The first lattice has a graph-generating lift
over the chosen first coordinate of height below 1 and norm 2.

In the second lattice, every lift over the *same* first
coordinate has second coordinate \(v'/t\), where
\(v'=(a+b t)/2\in A\) with \(a\equiv b\bmod2\).
The slope constraint \(v'\equiv c'u\bmod tA\) gives
\[
                   a\equiv 2v+2j q\pmod D,
                  \qquad j\not\equiv0\pmod p ,
\]
since the new residue is \(v\bmod q\) and \(-v\bmod p\),
and \(v\) is a unit at \(p\). Because \(p\) is odd, the
standard representative of \(2jq\bmod D\) has distance at
least \(q\) from zero. Every such \(a\) therefore satisfies
\(|a|\ge q-2|v|\ge q-2\sqrt D\). The second sheet alone gives
\[
 \text{height}\ \ge\frac{q-2\sqrt D}{2\sqrt D},
 \qquad
 \text{squared trace norm}\ \ge\frac{(q-2\sqrt D)^2}{2D}
\]
for sufficiently large \(q\). These grow respectively on the
scales \(\sqrt D\) and \(D\) with fixed \(p\).
Infinitely many eligible \(q\) exist by the elementary
\(1\bmod4\) prime argument (a prime divisor of a square plus one
avoids any prescribed finite set).

So there is a uniform bound if both coordinates of the common
mark may be chosen together, but no such bound even up to a
constant factor if the first coordinate is fixed and the local
sign choices are synchronized differently. This separates
unmarked local equivalence from the height of an actual fixed
integral comparison, in precisely the same positive frame.
