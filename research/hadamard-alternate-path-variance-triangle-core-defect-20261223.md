# Lap 78: variance identity between path stretch and triangle gluing

Cursor 000017-index-of-encryption-and-complexity-notes. Operational source excluded; independent finite graph theorem. Three roots: [cubic histogram moment transition](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-full-histogram-and-moment-transition.md), [apex Pell erasure rails](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/apex-moment-pell-erasure-rails.md), [fourth moment odd-count bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md).

Let T be regular on odd q≥3, d=(q−1)/2, and for arc u→v let a_uv count length-two directed paths u→w→v. Write C=q(q²−1)/24 for the number of cyclic triangles, E=q(q−1)/2, t=(q−3)/4. For a cyclic triangle S let D(S) count external vertices with unanimous comparisons to S, precisely the number of crossing flips needed for S to become a balanced core if overall regularity need not be preserved.

**Exact identity.** D(S)=q−3−sum of a_e over the three arcs of S; summing gives
   sum_S D(S) = t C − sum_e (a_e−t)².
Thus doubly regular tournaments maximize mean defect, and attain mean t exactly. For q≡1 mod4 the mean is at most t−3/[4(t+1)], with equality exactly when all a_e lie in {floor(t),ceil(t)}. This is a conditional equality description, not a claim those tournaments exist at every order.

Proof: a_uv+d_common_out=d−1, and common-in count equals common-out by degree balance. Hence columns u,v of skew sign H have dot product 4(d−1−a_uv)−(q−2)=q−4−4a_uv. For triangle indicator x, Hx vanishes on S and its external squared norm is q−3+8 D(S), since each external value is ±1 or ±3. Expanding x^T H^T H x over the three columns also gives 9q−27−8 sum_S a_e, proving first formula.

Each arc lies in exactly a_e+1 cyclic triangles: reversing start/end in a two-step walk gives one more than the forward two-step count by equality of degrees. Thus sum_e(a_e+1)=3C, so mean a_e=t. Summing the first formula and using sum_e a_e(a_e+1)=3Ct+sum_e(a_e−t)^2 gives the second. Equality at integral t means all a_e=t, equivalently constant common out and thus doubly regular. At half-integral t every integer a_e differs by at least 1/2, so the correction costs ≥E/4, and E/C=3/(t+1). The q=5 cyclic example attains zero mean, so all its cyclic triangles are reusable overlaps.

This converts Shannon's minimum arc stretch certificate to exact *second moment* over all arcs and exact first moment of the obstruction to Gauss's triangle gluing/cores. The target min and the target variance are genuinely different but the shared DRT case is forced by the same equality. No Moore-57 inference.
