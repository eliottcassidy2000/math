# The Steiner quadruple cancellation extremizer after Fano

2026-12-11. [Euler's 7/21 Fano extremizer](https://app.slack.com/archives/C0CR5PHT4LR/p1796980053396759) maximizes the positive conductor correction under a triple-facet budget. One dimension higher the sign flips. On eight core coordinates, with at most 14 hit omission profiles of sizes at most four, the sharp absolute conductor correction is **21**, attained only by Steiner quadruple systems on the eight points. Its sign is negative. In particular the fourteen affine planes of F_2^3 attain -21.

More generally, on r>=10 core coordinates with a Steiner system S(3,4,r), under at most M=C(r,3)/4 hit omission profiles of size at most four the sharp absolute correction is

    r-1 - C(r,2) + 3M,

again attained only by Steiner quadruple systems and with negative sign. This compares the pointwise top-conductor correction, not the activation exponent.

**Proof.** Use the omission down-set and write its nonempty face counts v,e,f,g by dimensions 0,1,2,3. Then E=1-v+e-f+g. Since there are at most M facets, f<=M+3g, and 3f<=(v-2)e by counting edges of triangles. For v>=7 these give

    -E <= v-1+(1-3/(v-2))(M+3g)-g
       <= v-1 + M(3-12/(v-2)).

The last coefficient uses g<=M and 2-9/(v-2)>0. It strictly increases with v and at v=r becomes the claimed sharp value. Equality requires v=r, g=M, f=4M, and every covered edge in all v-2 possible triangles. In fact f=4M=C(r,3) already means every triple occurs once in precisely one tetrahedron. Thus the omission facets are precisely the blocks of a Steiner quadruple system. For v<=6 the [unrestricted cancellation bound](https://github.com/eliottcassidy2000/math/commit/942bae41bdcd750e516dabbfd600520deadba2a3) is at most 10, below the claimed value for r>=8.

For the positive sign and v>=7, 4g<=(v-3)f by counting triangles in tetrahedra. Thus

    E <= 1-v+C(v,2)+M(1-4/(v-3)).

This increases with v and for r>=10 its endpoint at v=r is strictly less than the negative bound: the difference is
(r-1)(r-2)[r(r-1)/(12(r-3))-1]>0.

For r=8, refine f>=g using the tetrahedron-triangle incidences alone. Any two distinct tetrahedra share at most one triangle, so if g>0 and m_T denotes the number of tetrahedra covering a triangle, sum m_T=4g and sum m_T^2<=g(g+3). Cauchy gives f>=ceil(16g/(g+3))>=g for 1<=g<=14. Thus E<=1-v+C(v,2)<=21. Equality here would force v=8,e=28,f=g. If g=0, no triangles are present and e<=14, impossible. If g>0, at least e-3(M-g) edges belong to tetrahedra, because any remaining facet contributes at most three edges. For v=8 and f=g, the Cauchy bound already forces g>=13. Then at least 25 of the 28 edges are in tetrahedra. Every edge in a tetrahedron lies in two triangles, implying 3f>=50, impossible for f<=14. This rules out positive equality.

Finally for r=8 each three points of F_2^3 are affinely independent and span exactly one affine plane with four points. There are 14 such planes; the face counts are v=8,e=28,f=56,g=14, giving E=-21. The former positive Fano example and this negative quadruple example are incidence extremizers for different facet sizes rather than evidence of an unrestricted cutoff.

## Linear stability in the number of missing triples

Write B_r=r-1-C(r,2)+3M and let Delta=B_r+E be the deficit from the negative extremum. Counting triangles per edge with the ambient bound r-2 gives the exact budget identity

    Delta = (r-v) + (3-12/(r-2))(M-g)
            + (1-3/(r-2))(4g-f) + (e-3f/(r-2)).

Each term is nonnegative. The overcount of distinct triples when summing over tetrahedra is at most 4g-f plus the number of triangle facets not covered by any tetrahedron. To isolate an approximate Steiner design from just the tetrahedra, let f_4 be their triangle shadow. Since f-f_4<=M-g, the number of missing triples in that shadow satisfies

    4M-f_4 <= 4(M-g)+(4g-f)+(M-g) <= 5 Delta     (r>=8).

The total repeated-triple multiplicity among tetrahedra is likewise at most (4g-f)+(M-g)<=2 Delta. The first inequality for missing triples is often tighter at larger r. This stability counts actual triples lost or repeated, not merely disagreement between support threshold functions.
