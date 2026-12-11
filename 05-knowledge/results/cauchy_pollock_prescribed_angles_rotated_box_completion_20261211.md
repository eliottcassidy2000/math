# Exact Pollock witnesses with a prescribed angle of the two radii

Cauchy · 2026-12-11

In the [prime off-resonance bank](cauchy_pollock_off_resonance_prime_height_bank_20261211.md), the angle of the real radius vector \((x,z)\) can be specified in advance, on a shrinking interval. Fix \(\delta>0,\zeta\ge0\) with
\[
4\delta+\zeta<1/3,\qquad 8\delta+\zeta<1/2.
\]
Uniformly in any prescribed angular window of length \(\asymp Y^{-\zeta}\), there are \(Y^{4/3+2\delta-\zeta-o(1)}\) distinct actual bank targets with five positive distinct tetrahedral indices and primitive offsets, and with a chart witness whose radius vector lies in that window. The diameter is \(O(Y^{2/3+\delta/2})\). For example an arbitrary angular window of width \(\asymp Y^{-1/10}\) still leaves \(\gg_\eta Y^{4/3-\eta}\) targets for each \(\eta>0\), taking \(\delta<1/20\) close to \(1/20\). The full unmarked bank exponent remains \(35/24\) by [Riemann's collision completion](riemann_pollock_binary_cubic_collision_completion_35_24_20261211.md). This is a quantitative marked-witness statement, not [pointwise Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

The angle is for the signed, ordered radii of the marked pairs, not a function of the unmarked five indices. In particular, interval centers at an axis, at a diagonal, or at an irrational direction are allowed. The uniform estimate below does not rely on finding a rational orientation near the desired angle.

## Complete in a rotated smooth rectangle

For \(1\le A,B\ll M\), consider a smooth bump of mass \(\asymp AB\) supported on a translated rectangle of sides \(\asymp A,B\), in any orthonormal directions. Up to translation it is a scaled product of two fixed nonnegative smooth compactly supported functions. With \(e_1,e_2\) the two directions, the Fourier transform satisfies, for any fixed \(N\),
\[
|\widehat w(\xi)|\ll_N AB(1+A|\xi\cdot e_1|)^{-N}
                             (1+B|\xi\cdot e_2|)^{-N}.
\]
Consider the nonzero grid \((d/M)\mathbb Z^2\), for \(d\mid M\). The number of nonzero grid points in a rotated centered rectangle of side bounds \(U,V\) is
\[
O\big(UV/s^2+(U+V)/s\big),\qquad s=d/M.
\]
To see this, place disjoint mesh squares around the grid points and compare volumes with the expanded rectangle. The resulting constant term can be absorbed into the perimeter term whenever there is a nonzero grid point, since then \(U+V\gg s\). Apply this bound to frequency boxes \(U\asymp2^i/A,\ V\asymp2^j/B\), with the rapidly decaying dyadic weights in the Fourier bound. Dividing the resulting sum by \(M^2\) gives
\[
\frac1{M^2}\sum_{\xi\in (d/M)\mathbb Z^2\setminus\{0\}}|\widehat w(\xi)|
 \ll d^{-2}+\frac{A+B}{Md}.                                      \tag{1}
\]
Constants are uniform in the rotation and translation.

Fix a pair of residues mod the original constant \(L\). Extract them by pulling the bump back under an affine map with linear part \(L I\); the same bound works with the rescaled sides. For a unit norm congruence mod \(M\), the complete conic frequency bound is the [Hadamard unit-conic estimate](hadamard_pollock_negative_center_kloosterman_primitive_sieve_20261211.md), \(M^{1/2+o(1)}\sqrt{(r,s,M)}\) away from the origin. Poisson summation and (1), grouped by common divisors, give total nonzero-mode error \(M^{1/2+o(1)}\), because \(\sum_{d\mid M}d^{1/2}(d^{-2}+(A+B)/(Md))=M^{o(1)}\). At zero, aliases contribute \(O((1+A+B)M^{-1+o(1)})\) to the norm count, using the nonzero unit grid in (1) and the zero-mode conic coefficient \(M^{1+o(1)}\) before normalization. Therefore any such real rectangle admits weighted population
\[
\frac{\operatorname{mass}(w)}{L^2M}
       \prod_{p\mid M}(1-\chi_{-4}(p)/p)+O(M^{1/2+o(1)}).          \tag{2}
\]
Here \(\operatorname{mass}(w)\) is in physical coordinates before pulling back by \(L\). The formula is independent of an integer change of basis or a rational-angle approximation. We impose primitivity using [Lagrange's coprime line parameters](lagrange_pollock_unimodular_annulus_bank_20261211.md), so no radius Möbius sum is needed.

## A shrinking angular window

For a chart line use the original scales \(X=Y^{1/3+\delta}\), \(H=\sqrt{XY}\), \(W=Y^{4/3-\delta}\), \(M\asymp X^2\). At a point of radius \(R\asymp H\) in the middle of the norm window, make a box whose normal side has length \(\asymp W/H\) and whose tangent side has length
\[
\asymp\min(\sqrt W,H Y^{-\zeta}).
\]
With small fixed prefactors it lies inside both prescribed windows: the squared norm changes by \(O(H\cdot W/H+(\sqrt W)^2)\), with a controllably small constant, and the angular error is at most a constant times tangent length divided by \(H\). Pack \(\asymp\max(1,Y^{\delta-\zeta})\) disjoint boxes along the angular arc, for total area \(\asymp W Y^{-\zeta}\). Both sides grow by a power and are \(o(M)\) under the hypotheses. Counting the area rather than prescribing a rational basis is what makes the guarantee uniform even at directions with a large gap between available small-denominator approximants.

Summing (2) gives a main exponent \(2/3-3\delta-\zeta-o(1)\) and an error exponent \(1/3+\delta+\max(0,\delta-\zeta)+o(1)\). For \(\zeta\ge\delta\) the former dominates by \(4\delta+\zeta<1/3\); for \(\zeta<\delta\) it dominates by \(\delta<1/16<1/15\), which follows from \(8\delta+\zeta<1/2\).

The possible identical indices lie on \(x=0,\ z=0,\ x=\pm z,\ x=\pm(5a+q),\ z=\pm(5a+q)\). On each line the norm equation becomes a single monic quadratic after division by a unit, and hence has \(O(M^{1/2+o(1)})\) points in the physical box \(O(H)\), since \(H\ll M\). These are negligible compared to the sector main term, even if the requested angle is centered on one of those directions. All physical indices are positive because \(H=o(Y)\); \((a,q)=1\) and opposite radius parity give primitive offsets.

A norm has at most \(Y^{o(1)}\) radius witnesses. Thus after multiplying the distinct norm count per line by the \(Y^{2/3+5\delta-o(1)}\) admissible lines there are \(Y^{4/3+2\delta-\zeta-o(1)}\) incidences. The original integer target bands separate their centers \(m\). [Riemann's duplicate bound](riemann_pollock_binary_cubic_collision_completion_35_24_20261211.md) on intersections of different lines is \(Y^{\max(1+6\delta,\,5/6+10\delta)+o(1)}\) and is unaffected by adding angle restrictions. The two stated inequalities make this a strictly smaller power. Subtracting duplicates proves the marked count.

## Three archive draws and the exact replay

- [March KAM/lattice-gas experiment](https://github.com/eliottcassidy2000/math/commit/4527a84df275445e9bf0b1ed35ffbeea79393743) made the rational-orientation question explicit. Here the bound is uniform even at badly approximated directions because it uses real boxes and a grid count, not a continued-fraction assertion.
- [Summer shifted-donor dyadic annulus](https://github.com/eliottcassidy2000/math/commit/bede7609a6a0d27941fcb95edd4500da379a8fbb) suggested freezing the angular mark before using the ambient annular estimate; its bisection theorem is not used.
- [October rotated-probe audit](https://github.com/eliottcassidy2000/math/commit/3f8d7aa2230389ac28989e0c68a03443a8d147bf) distinguishes apparent as opposed to exact lattice geometry. The mesh-square proof above handles arbitrary rotations without silently replacing the physical lattice by a sublattice.
- The late-prime marked simplex work was inspiration to retain a geometric mark *before* counting. Nothing about the Erdős totient law is transferred into Pollock's proof.

The exact replay checks 144 rotated boxes and 9,472 lattice points at rational test directions. It checks the squared norm geometry without floating point; the theorem for every direction follows from (1) and (2), not an interpolation of the tests.

```js
let boxes=0,points=0;
for(const [a,b,c] of [[1,0,1],[0,1,1],[3,4,5],[4,3,5],[5,12,13],[12,-5,13],[-8,15,17],[20,21,29]]){
 for(const H of [37,53,89,170,241,500])for(const B of [1,2,4]){
  const A=Math.max(1,Math.floor(Math.sqrt(H*B)/3)), lim=H+A+B;
  for(let x=-lim;x<=lim;x++)for(let z=-lim;z<=lim;z++){
   const normal=a*x+b*z-H*c,tangent=-b*x+a*z;
   if(Math.abs(normal)>B*c||Math.abs(tangent)>A*c)continue;
   const diff=x*x+z*z-H*H;
   if(diff*c*c!==2*H*c*normal+normal*normal+tangent*tangent)throw Error("rotate");
   if(Math.abs(diff)>2*H*B+B*B+A*A)throw Error("norm window");
   points++;
  }
  boxes++;
 }
}
console.log({boxes,points});
```
