# The radius chord, the eighth staircase, and the missing factor-seven lift

**PROVED, scoped to the lattice and the stated affine marks.** No Gauss circle discrepancy bound, Chan–Pak proof, or Collatz descent theorem is claimed.

Let the corner on the quarter circle be (u,v). The pictured diagonal b joining (u,0) to (0,v) has length sqrt(u²+v²)=R, whereas the new chord d from (R,0) to (0,R) has length sqrt(2)R. This chord is x+y=R, not the chord rounded at the eighth-circle diagonal.

## Exact staircase

For real R≥0 set n=floor(R). Let C(R) count (x,y) in the closed eighth x≥y≥0, in the disk x²+y²≤R², strictly beyond the new chord x+y>R. With s=x+y, t=x−y, the cells have
```
R<s≤sqrt(2)R, 0≤t≤sqrt(2R²−s²), t≡s mod 2.
```
This is a descending staircase with an alternating parity mark. Let D=floor(R/sqrt(2))−floor(R/2). Then
```
N_disk(R) = 2n²+2n+1 + 8 C(R) − 4 D.
```
The diamond |x|+|y|≤R gives the first term. Every strict-cap point has eight images except the D positive diagonal points, which have four; axes cannot be in the cap. Thus the Gauss discrepancy is exactly eight times the area-subtracted strict cap after the explicit diamond/diagonal corrections:
```
N_disk(R) − πR² = 8[C(R)−(π−2)R²/8] + 2n²+2n+1−2R²−4D.
```
A square-sum edge lives in a row s=k². Its label, even before passing to the cycle palette, cannot name its position t.

## The factor seven is not a square-lattice similarity

Any rational linear similarity multiplying areas by seven would supply rational a,b with a²+b²=7, by looking at a first column. Clearing denominators and reducing modulo 7 forces both numerators divisible by 7 (−1 is nonsquare), then also the denominator, contradicting primitivity. More generally a lattice cell has squared radius divisible by 7 exactly when both coordinates are divisible by 7. This gives an exact decomposition: deleting those cells from the chord cap leaves C(R)−C(R/7). On an odd-to-odd affine Collatz edge 2^h y=3x+σ, σ=±1, h≥1, both endpoints cannot be divisible by 7. Hence this deletion preserves every marked edge, whatever the circle-count loss. Using 7I instead scales area by 49 and sends the constant σ to 7σ, not to another unit mark.

Here the historical [Chan–Pak two-edit filler bank](../05-knowledge/results/chanpak_lrc_two_edit_ports_20261123/FILLER-CIRCLES.md) retains its *named* two-edit path-count relation h↔7h. It is not produced by rigid scaling of this square lattice. The [Chan–Pak counting formulation](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) asks for realizations of path counts, not multiplications of geometric area. Our obstruction applies only to rational similarities and the indicated marked interpretation.

## A replacement in the hexagonal norm gives two different exact tests

Use Z[ω], ω²+ω+1=0, with norm x²−xy+y². Multiplication by 2−ω and its conjugate 3+ω gives respective integer matrices [[2,1],[-1,3]] and [[3,-1],[1,2]], both area multiplier seven in this realization. Direct inversion identifies their images:
```
A: y≡3x (mod 7)
B: y≡5x (mod 7).
```
On the affine mark, A loses precisely the phase h≡0 mod 3; B loses precisely h≡1 mod 3. Indeed substituting y=mx gives (2^h m−3)x=σ mod 7. If the coefficient is not zero, one residue for x survives, and that residue gives an integral inverse for the corresponding norm map. Not both maps can lift a given marked cell: their intersection forces x=y=0 mod 7. The two surviving tests at h≡2 concern *different* residues, not two witnesses for one mark. These are exact lattice preimages, not guarantees that the preimage lies in the old cap, is positive, has the required exact parity, or gives a descent.

For a concrete square-labelled row, at R=732 both (585,439) and (583,441) lie in the strict cap and have s=1024. The first satisfies 4y=3x+1 and lies in A; the second lies in neither A nor B. Their total and square label agree but the marks differ. This is an edge-level analogue of the lost marks in the [square-sum cycle palette](https://github.com/eliottcassidy2000/math/blob/1ec19e6d4f947d2d6c94913dbd3f5e551d04bdb8/research/first-25-square-sum-cycle-palette-and-five-edge-repair.md), not a new assertion about the cycle-space rank. The next transfer would need to convert these retained directions to the two actual edit ports of a tournament, or to a controlled first-hit mark in an integer orbit.
