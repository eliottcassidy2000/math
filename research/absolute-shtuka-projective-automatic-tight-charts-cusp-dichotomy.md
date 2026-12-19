# Bounded determinant energy automatically gives tight real charts

For N distinct primitive integral projective directions, put D(u,v)=|det(u,v)| and use the normalized log energy

    E_N = N^(-2) sum_(u != v) log(D(u,v)/N).

The [fixed-shape ellipse result](https://github.com/eliottcassidy2000/math/blob/48027ffffde013d82be817ae87b275a2d84bfe32/research/absolute-shtuka-projective-determinant-energy-all-fixed-shapes.md) and [moving-chart result under a maximum determinant bound](https://github.com/eliottcassidy2000/math/blob/d15fb15ad6e2b61e014213807139c9d98ff672d5/research/cauchy-projective-determinant-moving-chart-compactness.md) leave compactness as a separate question. The following removes the maximum-determinant hypothesis from real-chart tightness. It allows arbitrarily bad isolated outliers.

**Theorem.** For every sequence with uniformly bounded-above E_N, there is a sequence of real determinant-one coordinate changes such that, after scaling by sqrt(N), the empirical directional representatives are tight. Along any subsequence one can pass further to a weak limit of one of the following two forms, after rotations and bounded changes of coordinates:
1. A planar density on the positive half-plane bounded by 1/zeta(2). Its limiting continuum energy is at least the ellipse coefficient log(pi/6)-1.
2. A measure on the positive integer horizontal rows. In row y=b the density with respect to horizontal length is at most phi(b)/b; the masses over all rows sum to one. Equivalently its slope coordinate x/b has density at most phi(b). The limiting continuum energy bounds the discrete liminf from below.

Consequently an improvement over the ellipse must come from a row model, though possibly with a tight distribution on infinitely many rows. No O(N) bound on the maximum determinant is required.

## Universal negative tail, by charging the longer endpoint

For any real chart of determinant one, order the vectors by length. Fix a primitive u. For a fixed signed integer d, all solutions to det(u,v)=d differ by integer multiples of u. The disk of radius |u| meets this line in a chord of length at most 2|u|, so at most three solutions lie there. Charge each unordered pair to its longer vector. For T>=0 this proves

    #{ordered distinct pairs with D(u,v)<=T} <= 12 N floor(T).

It follows that the average negative log-tail below log(D/N)=-L is bounded by 12 (L+1) exp(-L) for L>=0, uniformly over all configurations. Indeed integrate the small-pair bound from L onward, adding L times the proportion already below -L. In particular the positive part of log(D/N) has uniformly bounded average whenever E_N is bounded above.

## Pick two good rows of the determinant matrix

Write C for a uniform bound on that average positive part. At least three quarters of the vectors have row average at most A=4(C+1). Among ordered pairs of these vectors, choose u,v with

    c N <= D(u,v) <= K N,

where c>0 is sufficiently small and K sufficiently large, both fixed. There are at most 12cN^2 pairs below the first endpoint by the universal count, and at most N^2/4 pairs above the second once log K is larger than 4A (using the good-row averages). The good-pair pool is larger than both discarded sets combined, for large N. Change signs or orientation so that det(u,v)>0. After the normalization by sqrt(N), use the determinant-one chart that sends these two vectors to s e_1,s e_2 where s=sqrt(D(u,v)/N) is bounded above and below. The coordinate magnitudes of any normalized w are |det(u,w)|/(Ns) and |det(v,w)|/(Ns). Thus the fraction outside radius R is O(1/log R), by the two good-row averages. The constants are uniform in N. This is real-chart tightness with no assumption about the farthest point.

## Planar and row alternatives

The normalized lattice in those charts has covolume 1/N. Rotate its shortest nonzero vector to (a_N,0) and extend this primitive vector to a basis ((a_N,0),(b_N,h_N)), with |b_N|<=a_N/2. Here a_N h_N=1/N and a_N=O(N^(-1/2)) by the elementary shortest-vector bound in dimension two. Signs of representatives can be chosen to put them in the nonnegative upper half-plane without affecting tightness or energies. If h_N diverged, a bounded disk could meet only row zero, where primitiveness permits at most one projective direction. Therefore h_N stays bounded above along subsequences of tight configurations.

If h_N tends to zero, the mesh tends to zero. For any fixed squarefree modulus Q, primitive lattice points avoid the zero vector in the two lattice coordinates modulo each prime dividing Q. The Q^2 residue cosets all have the same density asymptotically on a bounded rectangle: each has fundamental area Q^2/N and mesh tending to zero. Even for arbitrary subsets, this gives a cap of product_(p|Q)(1-p^(-2)) on the weak limiting density; sending Q through the finite prime products gives 1/zeta(2). If instead h_N tends to h>0, a bounded determinant-one diagonal adjustment puts each lattice in rows b in Z, with horizontal spacing 1/N and shear at most 1/(2N) per unit row. In positive row b the integer coordinate a must be coprime to b. Counting residue classes in a long interval gives the density cap phi(b)/b there. Row zero is still negligible. Tightness makes the total limit mass one in either case.

Finally, apply weak convergence of product measures to the logarithm truncated below at -L; it has a continuous extension at determinant zero and is bounded below. The diagonal makes only L/N difference. The universal negative-tail bound permits L to increase after the limit. This proves the asserted liminf. The planar ellipse bound extends from bounded-support densities to a full weak limit by restricting to increasing disks of mass w, renormalizing and dilating by 1/sqrt(w) to preserve the cap, then letting w tend to one. The log-determinant cost of the dilation is -log w, tending to zero. The negative logarithm is integrable by the same tail bound, and a divergent positive part cannot improve the coefficient.

The row case remains a genuine gap: the first two rows are already worse than the ellipse by the [exact strip calculation](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md), but the arbitrary-row minimum is not asserted here. This is a theorem about the elementary projective denominator product, not a construction of arithmetic Frobenius.
