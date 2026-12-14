# Gauss windows on a phase-colored Pascal staircase

This construction combines three archived operations that kept different data. The [fixed-Hamiltonian-path staircase](https://github.com/eliottcassidy2000/math/blob/c81ebafa90713acb2c8c7dca53184c89490f6f94/07-reflections/two-models-staircase-recursion.md) gives a tile per freely orientable arc, the [Pollock moment-pair windows](https://github.com/eliottcassidy2000/math/blob/51dd95e7b6fd78d25ac2a8b6690334fec5228d47/05-knowledge/results/pollock_gauss_circle_gap_spectrum_20261129/README.md) retain the exact circular boundary instead of replacing it by a square, and the [Selfridge Sierpiński-number cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/number-theory/sierpinski-78557-smooth-period-obstruction.md) gives modular colors. The [Rule 90 period-27 inverse](https://github.com/eliottcassidy2000/math/blob/main/research/rule90_inverse_shift_optimized_time27_108_20261213.md) already separates the colors' arithmetic periods from their physical spatial realization. Here the period is a color of an occupied staircase cell, not its radius or an assertion about the converse.

**Result.** Inside any fixed circular/elliptic window, triangle, or rectangle, the fraction of active Pascal cells where the seven Selfridge colors cancel under XOR has the same leading constant **22/81** as on the full Pascal triangle. The exact finite discrepancy in the count is O(2^m) at grid side 2^m. There is a genuine three-dimensional version for spheres, spheroids, tetrahedra and cuboids: extend the Pascal mask with one free coordinate, then the count discrepancy is O(4^m). These statements concern the mask, not the distribution of prime-gap labels on it.

## Four views of the same address

Set M=2^m. Keep vertices 0,1,...,M+1 on a fixed forward Hamiltonian path. Its free arc (i,j) with j≥i+2 has staircase coordinates

    n=j−2, x=i, y=n−i, with x+y=n<M.

The Rule 90/Pascal bit of this tile is binom(n,x) modulo 2; it is 1 precisely if x AND y=0 (addition has no carry). In square coordinates it is the binary matrix C_m[x,y]=1_{x AND y=0}, exactly the m-fold Kronecker power of [[1,1],[1,0]]. Each input bit has the three allowable choices (0,0),(1,0),(0,1), so it is a Sierpiński triangle, with 3^m active sites. The square-matrix coordinates and the marked tournament staircase are related by the displayed triangular shear. This is not a tournament isomorphism invariant.

For a solid add independent coordinates z_1,...,z_(d−2) in [0,M). Only x,y see the Pascal mask. This is the three-digit simplex support times a cuboid; the normalized observation window itself can be a ball, spheroid, simplex or cuboid. In dimension d its ambient digital mass is (3·2^(d−2))^m, not Euclidean volume. For example the lower-left half-square contains one third of the Pascal mass, not one quarter. This distinction is why the formula is a masked Gauss count, not a new bound on the ordinary Gauss circle discrepancy.

## Regional phase transfer

Let W be a fixed region in the unit d-cube whose boundary meets O_W(2^((d−1)l)) cells at dyadic level l. Disks, ellipses, spheres, spheroids, simplices and cuboids satisfy this: each boundary can be covered by finitely many Lipschitz graph patches. Apply W to normalized cell addresses x/M,y/M,z/M. Let A_m(W) count all active cells there; let A_(m,r)(W) count those of phase n=x+y≡r mod 36. Then, simultaneously for all r,

    A_(m,r)(W) = [2^popcount(r mod 4) / 81] A_m(W) + O_W(2^((d−1)m)).

For the proof first consider one full aligned dyadic cube of side 2^k in lattice units, k≥2. The two high coordinate prefixes of x,y either overlap in a set bit and the cube is empty, or their bits are disjoint and the low k bits independently have the three choices above. Prescribing n mod 4 leaves a weight 2^popcount(r mod 4) on the two low bits, out of nine. Now Fourier-invert the remaining count mod 9. At a nontrivial ninth root ζ, every remaining low digit contributes 1+2ζ^(2^j). For primitive order 9 the product through the six-bit cycle has modulus 57, because it is 2^6 Φ₉(−1/2). Order 3 uses a two-bit cycle of modulus 3. Therefore the largest exponential rate per bit is ρ=57^(1/6)<2 (since 57<64). The nontrivial Fourier contribution in this cube is O((2^(d−2)ρ)^k), including the independent coordinates. The zero character gives precisely the stated phase proportion, since a prescribed residue mod 4 chooses one class mod 9 for each of its nine lifts mod 36. Fixed high bits only rotate the nontrivial characters; their shift in n is a multiple of 4.

Partition W up to its boundary grid cubes into maximal fully contained dyadic cubes. At side 2^k, all but a possible root cube have a boundary-touching parent, so there are O_W(2^((d−1)(m−k))) such cubes. Their phase errors sum to O_W(2^((d−1)m)) by the geometric ratio ρ/2<1. Boundary cells and cubes with k<2 contribute at most that amount trivially. A finite union of aligned dyadic cuboids instead has the smaller single-scale error O_W((2^(d−2)ρ)^m), by a fixed dyadic decomposition. Neither argument estimates the uncolored lattice error for a round boundary.

## OR is not XOR, even locally

The seven arithmetic colors are (prime, period, exponent residue):

    (3,2,0), (5,4,1), (7,3,1), (13,12,11),
    (19,18,15), (37,36,27), (73,9,3).

For 78557·2^n+1, these cover every exponent; the modular checks require only the 36 phases and the stated periods. If the arithmetic colors are combined by OR no active cell is lost. If they are combined by XOR, the uncovered phases are

    1,4,10,12,13,16,21,22,25,28,30,33,34 mod 36.

Their class counts mod 4 are (4,5,4,0). Weighted by (1,2,2,4), this makes 22/81. Summing the regional phase formula proves the same cancellation proportion in every fixed observation window of positive digital mass, with relative error O_W((2/3)^m) whenever A_m(W) is bounded below by a positive constant times (3·2^(d−2))^m.

For Gilbreath, D^n g_j modulo two is the XOR of input parities g_(j+x) over the allowed x at each row n, with g the normalized half-gaps of odd primes. The tournament marks record those addresses and the Gauss window selects their geometry. The result proves that the arithmetic OR-cover cannot simply be substituted for signed/XOR transport: the loss is a positive fraction even in round or solid windows. It does not assign prime parities to the addresses, give an integer wall estimate, or prove a Sierpiński-number minimality claim.

## Exact replay

At m=12, the planar radius-3/4 disk in the first quadrant contains 403875 active cells, of which 109406 are XOR holes. The spheroid with axes 3/4,3/4,1/2 contains 568852241 active sites, of which 154497830 are holes. The integer predicates below avoid geometric tolerances.

```js
const cov=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
function hit(r){return cov.filter(([p,d,a])=>r%d===a);}
const h=[0,0,0,0];
for(let r=0;r<36;r++){
 const H=hit(r);if(!H.length)throw Error("uncovered");
 for(const [p,d] of H){
  const pow=n=>{let w=1;while(n-->0)w=2*w%p;return w;};
  if(pow(d)!==1||(78557*pow(r)+1)%p)throw Error("cover");
 }
 if(H.length%2===0)h[r%4]++;
}
if(h.join()!=="4,5,4,0")throw Error("phase weights");
const M=4096, A=Array.from({length:5},()=>[0,0]);
function visit(k,x,y){
 if(k){const q=2**(k-1);visit(k-1,x,y);visit(k-1,x+q,y);visit(k-1,x,y+q);return;}
 const R=9*M*M-16*(x*x+y*y);
 const Z=d=>{if(R<0)return 0;let t=Math.floor(Math.sqrt(R/d));
  while(d*(t+1)**2<=R)t++;while(d*t*t>R)t--;return Math.min(M,t+1);};
 const V=[+(R>=0), Z(16), Z(36), Math.min(M,M-x-y+1),4*x<3*M&&2*y<M?M/2:0];
 const hole=hit((x+y)%36).length%2===0;
 V.forEach((w,j)=>{A[j][0]+=w;if(hole)A[j][1]+=w;});
}
visit(12,0,0);
const want=[[403875,109406],[853178173,231719440],[568852241,154497830],
 [726479846,197380902],[604661760,164276224]];
if(JSON.stringify(A)!==JSON.stringify(want))throw Error(JSON.stringify(A));
```
