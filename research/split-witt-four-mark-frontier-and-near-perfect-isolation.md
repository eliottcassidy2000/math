# Four marked neighbors exactly, and an isolation bound for near-perfect parity faces

[Euler's one-hole rigidity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6b99cbd795b478e74ccf4e1d104bacb5d2f1d97e/sources/split-witt-one-hole-parity-face-rigidity.md) showed that one missing center completes uniquely. The [parity-contact matching](https://github.com/eliottcassidy2000/math/blob/fad78f9488ce3544cc095f9847b87300d7d96841/research/split-witt-mixed-neighborhood-five-seven-and-hamming-lengths.md) makes this a two-sided constraint: one completable face bounds the marks on *both* faces. In a full d-cube with d=2^j>=8 and N=2^(d−1)/d the exact maximum total for **four marked neighbors is 2N−4**. A genuine improvement on the deficit-per-mark line requires both parity-face codes to be uncompletable, and any such near-perfect code is quadratically far from every perfect face in number of center replacements at fixed deficit.

## A single completable face suffices for a two-sided mark bound

Let the even and odd center populations be N−a and N−b. Inside a parity face, centers have distance at least four; all distance-one contacts across faces form a matching. Let u_even,u_odd be the number of unmatched centers of each parity. Since a matched edge uses one center from each face,
```
u_even − u_odd = b−a.
```
If the even face can extend to a full open-perfect code by adding its a centers, every unmatched current odd center is adjacent to one of these added centers. It is adjacent to exactly one by perfect coverage. Each added center can pick up at most one of the unmatched odd centers, because two of its neighbors have distance two, whereas odd centers have distance at least four. Hence u_odd<=a, and the displayed equality gives u_even<=b. Therefore at most a+b centers are markable. The symmetric argument applies if the odd face extends. More generally if a partial extension of the even face leaves deficit c at that face, adding a−c centers assigns at most that many unmatched odd centers, and any residue of unmatched centers must lie in the holes of the extended code; this can be used with separate hole geometry rather than assuming completeness.

For four marks, any total greater than 2N−4 has a+b<=3, so one face has deficit at most one. It is completable by fullness or Euler's one-hole theorem. Then at most three marks fit, a contradiction. Equality is realized by the previous shifted extended-Hamming construction: remove four vertices on one side and mark their former partners. This avoids trying to classify unextendable two-hole faces just to answer the four-mark question. First possible failures of the line have at least two missing centers in *each* face.

## A fixed-deficit isolation estimate

Fix any full open-perfect code P in one parity face of the d-cube (linear or nonlinear), and any other center code C on that face with distance at least four and |C|=N−s. Put t=|C minus P|. If t>0, then
```
t+s >= (t d/2)^2 / [t d/2+2t(t−1)].
```
In particular
```
t >= d²/[8(s+1)] − d/4 + 1.
```
At fixed s, a near-perfect face either is a literal deletion subcode of the chosen perfect face or differs in quadratically many centers. For an uncompletable face the latter holds for **every** perfect face. This is a replacement-distance bound, not a claim of nonexistence.

Each x in C minus P has d opposite neighbors, all covered once by P. A center of P distinct from x that covers any of those neighbors is at distance two from x and covers exactly two of them. Thus precisely d/2 centers of P conflict with x, and all of them must lie in P minus C, of size t+s. For two different new centers x,y, they are at distance at least four. If their distance exceeds four, their conflict lists do not intersect. If it is four, common conflicting centers correspond to two-coordinate subsets of the four differing coordinates. Two such common centers from P have distance at least four iff their chosen two-sets are disjoint, so there are at most two. Let a_z count new centers whose conflict list contains z. Then sum a_z=t d/2 and sum a_z²<=t d/2+2t(t−1). Cauchy gives the first inequality. Since t+s<=(s+1)t, rearranging gives the second. The two-constant bound is independent of the nonlinear structure of P.

For s=2, any competing two-hole code not contained in a perfect face is therefore already at distance at least d²/24−d/4+1 in the direction |C minus P| from every full face. It cannot be produced by merely moving a handful of centers in a large Hamming cube. The proof does not decide whether such codes exist or how many of their holes can be marked.

Archive lenses: [bounded completion versus unique base](https://github.com/eliottcassidy2000/math/commit/7f82cd5c9d80ec4026f1fbafbba82fb8e8d707c4) suggests separating existence of *a* completion from closeness to the first one found; [lattice kissing and trefoil archive](https://github.com/eliottcassidy2000/math/commit/f30bb812779323d89df846a14c40f8aa10bbe767) suggests charging exact neighborhood overlaps rather than volumes; [per-ratio hyperbola and Ostrowski audit](https://github.com/eliottcassidy2000/math/commit/8350261ca9e275bbace8a920f2980127561fda44) motivates a second moment on the sparse competing lists rather than a single average. These results concern free common-neighbor syndrome cubes, not arbitrary determinant query branches or arithmetic gluing.
