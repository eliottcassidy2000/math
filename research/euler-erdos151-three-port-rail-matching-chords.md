# Reducible three-port receiver cycles with a matching of triangle-free chords

Extend [Kaczynski's unique three-port rail repair](https://github.com/eliottcassidy2000/math/commit/c4cb49921e7d5987beee6631a6e9089efed3164a). Let S be a physical cycle of its repeating marked chart. Assume G[S] is triangle-free and its nonrail edges form a matching. Then every exterior NAE coloring extends across S.

At h name the residual chart as in the original proof. Its incoming marks are P={0,1,5}, outgoing Q={1,5,6}. No chord neighbor can lie on P or Q, since it would form a triangle using a rail, forbidden in G[S]. Thus the chord port is one of 2,3,7. In the seven-site link, the neighbors of 2 or 3 are {5,6,7}, all with prescribed spoke bit b_h. Call such a chord endpoint uniform. The neighbors of 7 are {0,1,2,3}; call its endpoint mixed, with bit b_h at the named exceptional site 1 and 1−b_h elsewhere.

Color the exterior spokes by the original rule (bit b_h at 1,5,6,7 and 1−b_h at 0,2,3). If the chord port is not 7, fix b_h as the complement of the frozen color of 1–7 as before. At a mixed endpoint, 7 is not exterior, so b_h is free. The exterior one-center triangles are then legal. Choose phases for each matching chord independently:

* Uniform/uniform: both phases are already fixed, and their two rows are each constant. If they differ any chord color works; if equal use the opposite color.
* Mixed/uniform: take the mixed phase opposite the uniform bit. At the mixed exceptional site the two endpoint colors differ; elsewhere all equalities have the uniform color. Use its opposite on the chord.
* Mixed/mixed: if the exceptional exterior site is the same at both ends, take opposite phases. Then every pair of spokes differs. If they are distinct, take equal phases. The spokes differ at the two exceptional sites and otherwise agree in the single bit 1−b_h. Use b_h on the chord.

The matching assumption ensures no site receives two prescriptions. All three outgoing mark spokes remain exterior and constant b_h. Color every rail edge opposite its outgoing bit; this settles every triangle with two centers joined by a rail. There are no all-center triangles, completing the proof.

Archive routes: the earlier [two-pair boundary test](https://github.com/eliottcassidy2000/math/commit/f5df5d096aeb0da2538bef1c294073b2c728a4a7) motivates keeping the named exceptional site; the prior [one-clean-cut repair](https://github.com/eliottcassidy2000/math/commit/8523adf68dc3699ae51928542c5a359c9752d504) distinguishes chords from rails; the [two ordinary automorphism commutators](https://github.com/eliottcassidy2000/math/commit/95938cb2fa587f981c0db02297f9a5375a417de2) suggest separating a fixed scalar phase from a compensating named bit. Here the latter is an actual free phase precisely at port 7. Multiple chords at one site and center triangles require more than this independent matching argument. This is a selector reduction, not full Erdős #151.

## Upgrade: arbitrary triangle-free chords, not merely a matching

At every chart in the triangle-free center graph, all chord ports lie in {2,3,7}. Thus every Q-mark remains exterior and the constant-output rail rule still applies. A uniform endpoint at 2 or 3 remains uniform after restricting its neighbor set to exterior sites. At a mixed endpoint at 7, the exceptional site 1 remains exterior, while some of the three ordinary neighbors can be removed. The same single-exception rule and its phase tables therefore still apply. A chart with 7 as a chord port has free phase and is a mixed endpoint on exactly ONE chord. A chart without such a port has its phase fixed by the frozen edge 1–7.

Choose phases only on the disjoint mixed/mixed chords, using the table above, and choose all other free phases arbitrarily. A chord with at least one uniform endpoint needs no phase constraint: all agreements automatically have the single constant color of the uniform row, regardless of the other row, and one colors the chord opposite. Therefore arbitrary triangle-free chords are repaired. No center-triangle claim is made.
