# A recursive rank tiling of the entire Gilbreath collar

**Actual-prime necessary condition.** At width 4096, any hypothetical first failure after the existing anchored cutoff requires **63,831,647** actual odd cells in the full terminal collar if its final height is even, and **63,827,551** if odd. This strengthens Euler's [whole-width ribbon](https://github.com/eliottcassidy2000/math/blob/c9f77567f6310506d7047c97a38f1c245bedbdc9/research/gilbreath-whole-width-steinhaus-rank-before-the-ragged-block.md) on the same domain. This does not exclude a failure.

## Any short interval at any age can be a ribbon

Keep the [anchored setup and cutoff 17,043,456](https://github.com/eliottcassidy2000/math/blob/f88fb18faac5f9f026892129ed70f0a6b542eacd/research/gilbreath-collar-4096-newest-pivot-sliding-alignment.md). Work in the coordinate starting at c, the left edge of the terminal window. At age e, the corrected row is the restriction of the e-th binary difference of the marked degree-s Newton polynomial to [0,s−e]. For any interval [u,u+w) contained in [0,P), with w+e≤P, the anchor values in those w columns have rank w: align its top sampling blocks at phase c+u. The first w differences are a surjective triangular map of the P input bits in each block, and those input blocks span the entire width-P space. Every top read is before the hypothetical failure.

Put h=floor((s−e)/P). After fixing any of these w residues, the age-e Newton polynomial in the high address q has degree at most h, by Lucas, including at negative q. Its physical values at q=0,…,h−1 are all available in the terminal window for every selected residue. Discard q=h even if some or all of it is available. Interpolation from the h complete observations then loses only the common direction binom(q,h); hence the w-column terminal matrix has rank at least w−1. Its independent rows give at least w−1 independent Steinhaus top tapes in this width-w triangle. The child cells remain in the same high-address block. Rank here is about the actual terminal words, not about independence of prime gaps.

## Tile the opposite triangle without using inverted XOR

Let T(e,u,w) be the shrinking triangle at age e, residue u, width w: at age e+t it has residues u,…,u+w−1−t, for t=0,…,w−1. Define the opposite wedge E(e,u,w) by the remaining slots in the w by w square: at age e+t it has residues u+w−t,…,u+w−1 (empty for t=0).

Euler's original whole-width bank occupies T(0,0,P). To handle E(0,0,P), split w=2a. The exact disjoint subdivision of E(e,u,2a) is:
```
T(e+a,u+a,a)
E(e,u+a,a)
E(e+a,u,a)
E(e+a,u+a,a)
```
For the upper a rows this is just the one upper wedge. For the lower a rows, the left half is one of the remaining wedges, and the right half is split into the new shrinking triangle and a wedge. No inverted difference rule is assumed. Each new ribbon has its entire age range inside [0,P), so its start e' and width a satisfy e'+a≤P; the shifted rank test applies. This gives exactly 3^j exterior ribbons of width P/2^(j+1), down to width one. Every row/residue slot belongs to precisely one triangle.

## Counts and proof transfers

For each triangle of width w the [rank-(w−1) Steinhaus bound](https://github.com/eliottcassidy2000/math/blob/a20c4262723af1b6b5e13e6595211a0781527d33/research/gilbreath-high-residue-ribbons-and-outside-xor-mass.md) applies. Alternatively the [all-age motif test](https://github.com/eliottcassidy2000/math/blob/438566350e417928913ae27dfd55de937d0cc194/research/gilbreath-all-4096-ages-motif-and-ribbon-mass.md) pays one per slot, useful in the smallest triangles. Add the larger bound per triangle. All widths are dyadic; the even formula applies for w≥16. Subtract at most P actual odd cells if the final height is odd to undo the correction, since only the last cell of each age can change. Summing the squares of the widths gives lead term 4P² with an O(P^(log₂3)) shortfall for this certificate when both prime certificates are available at width P.

Separate archive moves: [guarded ternary Ferrers allocations](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) suggested keeping a local frame through three child copies; [Plotkin digit-degree coding](https://github.com/eliottcassidy2000/math/commit/fc13beb056250016c9307348a367fbf45060d47f) supplies the dyadic coordinate viewpoint; [a zero-cost gluing cut need not persist across overlaps](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) motivates charging only disjoint physical cells rather than crediting the same rank repeatedly. Here the three-way subdivision is used only for regions; every XOR operation still has its original direction.

```js
function G(w) {
  const a=w*(w+1)/2, b=w*(w-1);
  return w<16?Math.max(a,b):Math.max(a,b,2*w*w-17*w/2+5);
}
const P=4096;
let z=G(P);
for(let w=P/2,m=1;w>=1;w/=2,m*=3)z+=m*G(w);
if(z!==63831647 || z-P!==63827551)throw [z,z-P];
console.log(z,z-P);
```
