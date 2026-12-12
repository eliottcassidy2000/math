# Two marked proof routes: real quintics and Hofstadter Q

These are partial results for the two requested problems, not resolutions. The reusable idea is to keep the marks that a coarse count deletes: which connected component owns a real root in a projection, and which parent address the recurrence reaches for the first time.

## Real quintics: a node-free real branch curve with marked fold ovals

The [quintic conjecture](https://conjectures.io/problems/hilbertcatalog-hilbert16quinticsurfaces-conjecture) predicts at most 23 real connected components for a quintic in \(\mathbb{RP}^3\) with smooth complexification. [Orevkov](https://www.math.univ-toulouse.fr/~orevkov/q23.pdf) attains 23. [Degtyarev–Kharlamov, §3.5.7](https://arxiv.org/pdf/math/0004134#page=31) gives the two possible topological types at 25: \(24S^2\sqcup N_5\) or \(23S^2\sqcup T^2\sqcup N_3\), where \(N_g\) denotes a nonorientable surface of genus \(g\).

Here is a projection certificate for a counterexample. Let \(X\) be the real surface. The odd degree gives nonzero mod-two homology class, and there is exactly one nonorientable component \(N\). Indeed a nonorientable embedded surface is one-sided in the orientable ambient \(\mathbb{RP}^3\), hence has nonzero mod-two Poincaré dual; two disjoint such surfaces would have zero cup product, contrary to the square of the degree-one generator. Every orientable component separates, since the integral second homology of \(\mathbb{RP}^3\) vanishes. For each such component \(S_i\), let \(D_i\) be its side that avoids \(N\).

A generic projective line cannot enter three distinct \(D_i\)'s: each would require two intersections with its boundary (the line cannot be contained there because it meets \(N\)), and the same line meets \(N\) an odd number of times. For at least three orientable components this also proves pairwise disjointness of the \(D_i\)'s: if two overlapped, perturb a line joining a point from their overlap to a point in a third open side.

Project from a generic real \(p\in D_0\) to the plane of line directions. The ramification is the polar complete intersection of types \(5,4\) and has genus 51; the branch curve has degree 20. Use the ordinary folds/nodes/cusps description of [generic projection of a smooth surface](https://webhomes.maths.ed.ac.uk/cheltsov/kulikov/pdf/2008.pdf). Every real projective line through \(p\) yields two **odd-multiplicity** roots on \(S_0\) by entering and leaving its side, and at least one on \(N\). Hence the branch curve has **no real nodes**: two ordinary real double roots would require four more multiplicities, as would a conjugate pair of nonreal double roots at a solitary real node. Real cusps can only belong to \(S_0\) or \(N\).

For \(i\ne0\), let \(U_i\) be the directions whose lines enter \(D_i\). It is an open connected set. Each such line has exactly two simple roots on each of \(S_0,S_i\) and one on \(N\), exhausting degree five. Conversely, the connected five-simple-real-root chamber owning a pair of \(S_i\) roots has precisely those directions. At every boundary direction a pair of \(S_i\) roots meets in one **ordinary double root** (their multiplicities plus the other three roots still exhaust the degree). The local fold model gives a smooth boundary with no cusps or crossings. Distinct marked shadow closures are disjoint, since a direction in two closures would require separate pairs, again exceeding the degree.

The two \(S_i\) roots, including their coincident endpoint at a fold, give a continuous midpoint in the affine line obtained by removing \(p\) from each projective line. Subtract the unique simple \(N\) root in that affine line: this never vanishes, since the segment between the \(S_i\) roots lies in \(\overline{D_i}\), disjoint from \(N\). This nonzero vector gives a section of the direction line bundle over the closed shadow, so that the shadow lifts to the sphere of oriented directions and is planar. The two sheets over the shadow are glued along the fold boundary. Therefore \(S_i\) is the double of this planar surface; if \(S_i\) has genus \(g\), the shadow has \(g+1\) smooth boundary circles.

Thus, with \(p\) inside a sphere, the two possible 25-component types force respectively **23 or 24 disjoint smooth fold ovals** of a degree-20 branch curve with *all* nodes nonreal. Generic plane sections through \(p\) meet at most five marked shadows: every such shadow contributes a distinct component of the section, and \(S_0,N\) use two of the seven Harnack slots.

There is also an exact Euler side constraint. Write \(P\) for the open region of five distinct real roots and \(c\) for the number of real cusps. The regular complementary region has three real roots. The smooth fold locus has four distinct roots and compactly supported Euler characteristic \(-c\) (normalize the real curve, a disjoint union of circles, and delete the cusps). Each cusp has three distinct roots. Integrating fiber Euler characteristics over the direction plane gives
\[
 \chi(X)=3+2\chi_c(P)-c.
\]
The missing step is an obstruction on the *marked* fold ovals for polarized quintic projections; Harnack on the genus-51 ramification alone is too weak. This route complements the [branch-lattice filter](https://github.com/eliottcassidy2000/math/commit/7394201be15d6ff08011607f240adb4409e9e536) and [plane-pencil saddle test](https://github.com/eliottcassidy2000/math/commit/261608f79b7b19224a86b3146bdf06146c735593).

## Erdős #422: every total ordinary Q solution has infinitely many descents

[Erdős #422](https://conjectures.io/problems/erdos422-erdos-422) (see [Erdős–Graham, printed p. 83](https://mathweb.ucsd.edu/~ronspubs/80_11_number_theory.pdf)) asks about omitted values of the ordinary Hofstadter recurrence \(Q(1)=Q(2)=1\),
\[
 Q(n)=Q(n-Q(n-1))+Q(n-Q(n-2)).
\]
Totality of these seeds is not known. The following statement is conditional only on totality, and in fact allows any finite initial positive seeds followed by the same recurrence.

**Claim.** Every such total solution has infinitely many strict descents.

Assume it is eventually nondecreasing. Then \(Q\) is unbounded: if eventually constant \(K>0\), both parent addresses tend to infinity and the recurrence says \(K=2K\). Define its first parent address \(u_n=n-Q(n-1)\). Its second parent is \(u_{n-1}+1\). The addresses \(u_n\) are unbounded (otherwise both lookups and then \(Q\) would be bounded), with upward increments at most one in the monotone tail. For any sufficiently large \(t\), let \(n\) be the first time that \(u_n=t\). Then \(u_{n-1}=t-1\) and \(u_{n-2}\in\{t-2,t-1\}\). In particular
\[
 Q(n)=2Q(t),\qquad Q(n)-Q(n-1)\in\{\Delta_t,2\Delta_t\},
 \qquad \Delta_t=Q(t)-Q(t-1).
\]

If \(\Delta_t\ge2\), then \(u_{n+1}=u_n+1-(Q(n)-Q(n-1))\le t-1\). The address is positive by totality; \(t\) can be taken so large that \(Q(t-1)\) dominates the entire exceptional prefix, as well as all monotone-tail values at addresses at most \(t-1\). Then
\[
 2Q(t)\le Q(n+1)=Q(u_{n+1})+Q(t+1)\le Q(t-1)+Q(t+1).
\]
This forces \(\Delta_{t+1}\ge\Delta_t\ge2\), and the same proof iterates at every sufficiently large \(t\). But totality gives \(Q(t)\le t\) from the validity of the first lookup at time \(t+1\), contradiction. Thus the assumed monotone tail must have only increments 0 or 1 beyond a cutoff.

In this slow tail, whenever \(\Delta_t=0,\Delta_{t+1}=1\), the same first-hit calculation gives \(Q(n-1)=Q(n)=2Q(t)\), hence \(u_{n+1}=t+1\) and \(Q(n+1)=2Q(t+1)=Q(n)+2\). This contradicts slowness at \(n\); \(n\ge t+1\) tends to infinity with \(t\). Therefore no sufficiently late increment 0 is followed by 1. The increments eventually stabilize at 0 or 1. The former contradicts \(K=2K\); the latter makes \(u_n\) bounded, also impossible. This proves the claim.

The first-parent clock is analogous to an explicitly marked return line in our spatial Rule 30 work: the gain is exact coincidence of both lookups \(u_n=u_{n-1}+1=t\) at a first ascending hit, not average growth in \(n\). This differs from [the related parity-perturbed Q recurrence of Cloitre](https://arxiv.org/abs/2604.06237), and from Euler's [bound on long 0/1 windows](https://github.com/eliottcassidy2000/math/commit/45b2d1f82d5f4831c8def690d96ea2a1d3a583). Infinitely many descents explain why a monotone surrogate cannot settle the problem. They do **not** imply infinitely many omissions: later backtracking can revisit skipped levels. The next target is a constraint linking descent-return addresses to the number of skipped levels actually repaired.
