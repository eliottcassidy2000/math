# Erdős 600 rooted-forest overlap depends exponentially on the named layer alignment

22 Dec 2026. Extends [Neményi's exact one-star deletion overlap](https://github.com/eliottcassidy2000/math/blob/2ccba7bcc8f1e16ecc02b20e9b441addca69fbef/research/nemenyi-erdos600-full-forest-intersection-overlap-sharp-deletion-constant.md), [Weil's one-parent observation](https://github.com/eliottcassidy2000/math/blob/0760b484d629dc9d1f682045551f37effc34ba20/research/weil-erdos600-single-origin-parent-separates-root-indistinguishability.md) and [Parmenides's partition ratio](https://github.com/eliottcassidy2000/math/blob/6ed8d737af24d9c55ab497650b89c9b39d84c5a8/research/erdos600-subdouble-rooted-forest-mass-crossover.md). Restricted equal-size retirement boards A=U_j square K2, B=X_(j+1). Consider observation of the complete rooted forest on named common vertices, not unlabelled isomorphism. The alignment is itself part of that observation.

Use the usual labels o0,o1 and (shore s, nonempty base S, last bit b). Keep o0 and o1 aligned to the extra singleton on left and right respectively. Independently flip the last binary coordinate of B on either shore when identifying with A; let f0,f1 be the two flip flags. This does not change either abstract graph. At critical z=theta*j/2^(j-1), fixed theta>0, the overlap (1-TV) has the following precise asymptotic:
```
flags (0,0) or (1,1):  e^-5 (2theta+1)/[4j(2theta+3)]
flags (1,0):           theta/[2e^6(2theta+3)]
flags (0,1):           2theta^2/[e^8(2theta+3) j 2^j].
```
So the four elementary chart choices have three genuinely different scales: positive limiting overlap, reciprocal dimension, and exponentially small. This does not compare unlabeled forests or claim these four alignments optimize over all vertex bijections.

## 1. The exact common edge sets
Within the two nonempty base shores all cube edges and vertical padding are present under all four alignments. The exceptional pair edge o0-o1 is always present. The B singleton matching on the two base nonempty singletons is common exactly when f0=f1. The B star from o0 is common exactly when f0=1, and the one from o1 is common exactly when f1=0. This follows from its original layer-one connections and the A origin edges' matching physical layer. Hence no-flip and both-flip each remove one j-edge exceptional star, as in Neményi. The (1,0) chart removes just the j ordinary matching edges, keeping both stars and exceptional edge. The (0,1) chart removes both stars AND all j ordinary matching edges, so the intersection consists of the disjoint graph D = two copies of P_j square K2 and one K2, where P_j is the punctured j-cube. In every case overlap is Z_intersection/Z_A because Z_A>=Z_B by the known sorted spectrum.

## 2. Singleton resolvent estimate used twice
Let Q be either punctured (j+1)-cube Laplacian, or P_j square K2 Laplacian. Let H be respectively the entire singleton level or the j singleton-base vertices of one specified layer. The compression of G=(Q+zI)^(-1) to H has by permutation symmetry one radial eigenvalue r and one repeated standard eigenvalue s. At our critical z,
```
r -> 1/(4theta),     j s -> 1.
```
Both graphs have constant mode with squared overlap |H|/|V| on the unit radial vector, and every nonconstant eigenvalue >=1: the punctured cube gap follows by zero-extending a mean-zero vector to the full cube then subtracting the degree correction, and Cartesian padding preserves the minimum gap. The constant contribution to r is |H|/(|V|z)->1/(4theta). For any unit vector on H, after centering Q at jI, its second and fourth moments are O(j),O(j^2): the degree difference from j is bounded, and one or two adjacency operations stay on bounded levels, where each consecutive level incidence has norm <=sqrt((k+1)(j+1-k))=O(sqrt(j)); vertical edges have norm one. Thus off the zero mode the spectral mass below j/2 is O(j^-2), while the rest gives reciprocal 1/j+O(j^-3/2) by Cauchy-Schwarz. The lower spectral bound of 1 pays the reciprocal tail. For a standard vector there is no zero part; this proves both limits. Adding 2 times the singleton port projection on the other layer changes only bounded diagonal entries at bounded levels and preserves the gap on the standard sector, so j s->1 there as well.

## 3. Both stars retained, matching deleted
The (1,0) intersection E has two punctured (j+1)-cubes, linked only at their extra singleton pair. In the symmetric/antisymmetric shore decomposition both B and E have the same even block Q. Their odd blocks respectively Q+2D_H and Q+2e_pe_p^T where p is one distinguished singleton in H, |H|=j+1, D_H the projection. The determinant lemma gives the exact finite ratio
```
Z_B/Z_E = (1+2r)(1+2s)^j / [1+2(r+j*s)/(j+1)].
```
By section 2 this tends to e^2*(1+1/(2theta)). The partition ratio Z_A/Z_B tends to 4e^4*(2theta+3)/(2theta+1); divide to obtain the middle formula.

## 4. Both stars and matching deleted
Let D0 be two copies of P_j square K2, without K2. Let C0 add just the j ordinary matching edges at layer zero, no exceptional vertices. The even block of C0 equals the one shore Q, and odd block is Q+2D_0. Therefore exactly Z_C0/Z_D0 = (1+2r)(1+2s)^(j-1), again tending to e^2*(1+1/(2theta)) by section 2.

Recover B from C0 by adding an extra vertex on each shore, connecting it to the j singleton ports of layer one and to its mirror extra vertex. In shore sign delta=0 or 2, write Q_delta for that block of C0. The corresponding B+z block is
```
[j+delta+z, -w^T; -w, Q_delta+zI+D_1]
```
with w the vector of ones on the j layer-one ports. Eliminating the extra coordinate leaves the effective port potential D_1-ww^T/(j+delta+z). This has eigenvalue 1 on the j-1 standard port directions and (delta+z)/(j+delta+z) on the radial port direction. Thus using the exact resolvent compression r_delta,s_delta of Q_delta+zI on those layer-one ports,
```
Z_B/Z_C0 = product_{delta=0,2} (j+delta+z) (1+s_delta)^(j-1)
                                     * [1+(delta+z)r_delta/(j+delta+z)].
```
The standard factors tend to e each by the estimate in section 2. Both radial factors tend to 1: even r_0=O(1) at fixed theta and odd r_2<=r_0 in PSD resolvent order. Thus Z_B/Z_C0~j² e².

D=D0 disjoint K2, so Z_D=z(z+2) Z_D0. Combining gives
```
Z_D/Z_A ~ z(z+2) / [j² e^4(1+1/(2theta)) * 4e^4 (2theta+3)/(2theta+1)]
         ~ 2theta²/[e^8(2theta+3) j 2^j].
```
This is exactly the last asserted scale, derived from the disconnected common support, not higher-dimensional spectral ordering.

## 5. Finite controls
Built the complete labeled graph for j=1,...,6 and all four flags at theta=1, checked deleted edge count j,3j,j,j in order (0,0),(0,1),(1,0),(1,1). Direct floating-point positive determinant elimination on the integer Laplacians shifted by z gave, at j=6 (254 vertices), Z_intersection/Z_A respectively .00040365197556, .00000096245694513, .00076288466741, .00040365197556. These are finite sanity checks, not asymptotic proof. Replay: replace B's last bit b on nonempty base supports by b xor f_s, keeping exception labels unchanged; intersect the two edge lists. Connectivity and all deletion counts follow exactly from the edge description.

## Three older mechanisms
- [March tournament tiling/even-graph subcode](https://github.com/eliottcassidy2000/math/commit/ed309d28561b839891f5e07885c30975f9a96bba) fixes a physical base path and distinguishes the rest of the orientations by flipping named bits; our layer flip changes the actual shared edge support while leaving abstract spectra fixed.
- [Finite-prime Schur defect in cyclic-complement model](https://github.com/eliottcassidy2000/math/commit/7bfb63e92664287a5a10b496db27ff841e823eef) exemplifies retaining the exceptional Schur coordinate after quotienting the unchanged bulk. Here the two exceptional origins price the finite-dimensional determinant separately from the standard factors.
- [July arborescences as determinantal relaxation of tournament H](https://github.com/eliottcassidy2000/math/commit/b03097a122e5a1be9465ca8d663eb0e054960ff6) gives an earlier marked tree-versus-Hamilton distinction; full common rooted forest support is stronger than either side's root count or spectral invariant.

Weil's parent read and Neményi's canonical deletion constant describe a specific valid common alignment. The new result shows why choosing alignment is a substantive mathematical operation, not an irrelevant relabeling of an observation experiment.
