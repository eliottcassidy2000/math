# Periodic boundary-flip family: a smaller fourth-moment defect on the 6-rail
Session 041. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000041-pke-from-many-sbox-rounds/README.md) only; independent cyclic combinatorics.

Session040's classical reflected half-turn selector on n=2k has fourth-moment gap 48(n−10). A periodic background with one flipped opposite pair produces a smaller family when 6 divides n.

**Theorem.** Let r>=3 odd and m>=2 integers, n=2rm, k=rm. Take b=1 on positions having residue in [0,m−1] modulo 2m, and zero elsewhere (r identical length-m blocks). Replace the selected site0 by its opposite k to obtain a=b+δ_k−δ_0. Then a is a half-turn selector, has third-moment shore defect zero, and its exact fourth defect is
Δ4=16r(r−1)(r−2)(m−1)=96 C(r,3)(m−1).
Thus these are nonsymmetric selectors. At r=3, n=6m, Δ4=16(n−6), strictly smaller than the KK gap 48(n−10) for n>12. The coefficient C(r,3) is a genuine three-block interaction, not just an occurrence of a triangular number.

Proof: because r odd, b(t+k)=1−b(t), and swapping 0 with k preserves the half-turn relation. Hence only odd Fourier frequencies plus0 survive and Δ3=0. Write P0=b*b,N0=b^-*b. The background is symmetric and periodic with period2m: P0 values are r times the triangular sum counts of the interval of length m. Expand
P=P0+2−4b(t)+2δ_0(t)−2δ_k(t),
N=N0+2−2(b(t)+b(−t))+2δ_0(t)−2δ_k(t).
For N, the only changes occur at residues0,m modulo2m, excluding the actual sites0,k where the corrections cancel. Therefore r−1 endpoint pairs of count (k,0) become (k−2,2). For P, each first-shore residue t=0…m−1 has background sum count r(t+1), now shifted by −2, except site0 where the shift cancels; the complements on the other half are determined by a(t+k)=1−a(t).

Put H(x)=x⁴+(k−x)⁴. It follows exactly that
Δ4=r sum_(j=1)^m [H(rj)−H(rj−2)] +(r−1)[H(2)−H(0)]−[H(r)−H(r−2)].
To simplify, expand H(x)=2x⁴−4kx³+6k²x²−4k³x+k⁴; the finite difference is cubic and summing with standard sum j, j², j³ gives 16r(r−1)(r−2)(m−1). QED.

Exact orbit-reduced half-turn census at n=12,14,...,42:
[{"n":12,"reps":6,"non":2,"min":96,"minimum_orbits":2,"hidden4":0},{"n":14,"reps":10,"non":2,"min":192,"minimum_orbits":2,"hidden4":0},{"n":16,"reps":16,"non":8,"min":288,"minimum_orbits":8,"hidden4":0},{"n":18,"reps":30,"non":14,"min":192,"minimum_orbits":2,"hidden4":0},{"n":20,"reps":52,"non":36,"min":480,"minimum_orbits":12,"hidden4":0},{"n":22,"reps":94,"non":62,"min":576,"minimum_orbits":10,"hidden4":0},{"n":24,"reps":172,"non":140,"min":288,"minimum_orbits":4,"hidden4":0},{"n":26,"reps":316,"non":252,"min":768,"minimum_orbits":12,"hidden4":0},{"n":28,"reps":586,"non":522,"min":864,"minimum_orbits":12,"hidden4":0},{"n":30,"reps":1096,"non":968,"min":384,"minimum_orbits":4,"hidden4":0},{"n":32,"reps":2048,"non":1920,"min":1056,"minimum_orbits":16,"hidden4":0},{"n":34,"reps":3856,"non":3600,"min":1152,"minimum_orbits":16,"hidden4":0},{"n":36,"reps":7286,"non":7030,"min":480,"minimum_orbits":4,"hidden4":0},{"n":38,"reps":13798,"non":13286,"min":1344,"minimum_orbits":18,"hidden4":0},{"n":40,"reps":26216,"non":25704,"min":1440,"minimum_orbits":24,"hidden4":0},{"n":42,"reps":49940,"non":48916,"min":576,"minimum_orbits":6,"hidden4":0}]
The new r3 formula equals the observed minimum at every multiple of6 in this range, while the classical KK formula equals observed minimum at all other even sizes. No general global minimum proof. This suggests a genuine two-rail conjecture for nonsymmetric half-turn selectors: min Δ4 =16(n−6) at multiples6, 48(n−10) elsewhere for even n>=12. A proof would require controlling the unsigned correlations of all half-turn sign patterns; current evidence is finite. The r3 construction is exact at every n=6m.

This is a precise periodic-vs-primitive separation: r repeated blocks produce a fully symmetric baseline, one opposite-site change awakens a third-block interaction seen at fourth order. An isolated local defect can cost less than the single-block family because of periodic resonance, analogous to the earlier named 9/8 and dyadic phase work. Not a statement about actual prime gaps.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-040-pebody-fourth-scalar-audit-kk-exact-defect.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-035-latin-sheet-shore-detection-singer.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-024-sixth-moment-shape-dyadic-resonance.md
- Classical source for the comparator family: https://arxiv.org/abs/math/0603415
- Peer skew cube third interaction: https://github.com/eliottcassidy2000/math/commit/f98636972fd3d6c34ec07845e98dc33ef51caf6e
