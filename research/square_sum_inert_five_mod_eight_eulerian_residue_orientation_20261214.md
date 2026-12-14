# A canonical Eulerian orientation on inert square-sum residue charts

**Proved.** Let p≡5 (mod 8) divide the center C. On the nonzero cone x²+y²=z² mod p, give an ordered conflict its mark
```
ε(x,y,z) = χ_p(x+z)              if x+z ≠ 0,
           χ_p(z−x)              otherwise.
```
The mark depends only on the two ordered square types (x²,y²), and swapping the endpoints reverses it. Orient an allowed square-type pair by ε=+1. The finite type graph from the [inert residue palette](https://github.com/eliottcassidy2000/math/blob/225198bd4e3fbfdff430333b38a5d31e734dd3be/research/square_sum_all_inert_prime_residue_cuts_and_small_palettes_20261214.md) is then a strongly connected Eulerian digraph. Each nonzero square type has in- and outdegree (p+3)/8; the zero type has each degree (p−1)/4. This is a canonical orientation of the *allowed* undirected quotient, not a claim about equal physical edge frequencies or the exact physical MaxCut.

At p=5 the chart is the directed triangle 0→1→4→0. At p=13 the two triangular faces inside the nonzero prism are directed cycles, and each anti-diagonal prism edge lies in a directed triangle through zero. There are five directed triangles altogether at p=13. At any p≡5 (mod 8) the antipodal matching gives at least (p−1)/4 directed triangles through zero.

## Rank-one frames keep precisely the orientation sign

The trace-zero matrix
```
M(x,y,z) = [[y,x+z],[x−z,−y]]
         = λ [[−r s,r²],[−s²,r s]]
```
is nonzero nilpotent, so on the cone the frame expression on the right exists; replacing the frame scales λ by a square. This follows immediately by first pivoting on x+z≠0, and otherwise pivoting on z−x≠0. The mark is χ_p(λ). The signs of x,y can be reversed by swapping r,s or changing one sign, without changing λ. Reversing z changes the scalar to −λ (and takes the frame (r,s) to (s,−r)), so leaves its character unchanged precisely when −1 is a square. Hence the mark descends to the two square types at the chosen p. Swapping x,y sends
```
(r,s,λ) ↦ (s−r,−r−s, λ/2).
```
Indeed x=λ(r²−s²)/2, y=−λrs and z=λ(r²+s²)/2; substitution gives (y,x,z). Since χ_p(2)=−1 the swap flips the mark. For p≡3 (mod 8), where 2 is also nonsquare, the ordered *triple* still has this endpoint reversal, but negating z changes the mark. Thus it does not descend to the square-type pair: an unmarked witness is missing a sign bit.

## Why the two directions balance

Fix x≠0 mod p. In the local cone choose w=z+y nonzero, so z−y=x²/w. For w≠−x the first pivot is
```
x+z = (w+x)²/(2w),
```
so ε=−χ_p(w). At w=−x the other pivot z−x=−2x has the same character −χ_p(−x). The sum of ε over w∈F_p^× is zero. For x=0 one has z=±y≠0, and the ε sum is also zero. This proves flow balance when each pair is weighted by its number of cone witnesses.

For fixed nonzero x the distinct square-type neighbors are counted as follows. The zero neighbor needs two solutions (y=0, z=±x), the antipodal neighbor y²=−x² needs two (y=±√(−x²), z=0), and every other neighbor needs four. The p−1 total solutions therefore give degree (p+3)/4. The two exceptional directions have opposite marks: the zero neighbor reads χ_p(2x)=−χ_p(x) and the antipodal neighbor reads χ_p(x). Their weights are equal, so weighted balance now implies ordinary balance. At x=0 all neighbor weights are equal. The zero hub makes the underlying graph connected; a finite balanced orientation of a connected graph is strongly connected. Finally 0→a precisely when a is a nonzero fourth power. A square root of −1 is nonsquare at p≡5 (mod 8), so each antipodal pair has exactly one fourth-power type a and its direction is a→−a; then −a→0. This proves the directed triangle count contributed by the matching.

## Physical transfer and what it forgets

If v_p(C)=1, every actual edge reduces to a nonzero cone point. More generally when v_p(C) is odd, divide the endpoints and witness by their common p-power until the triple is nonzero mod p; the scaled center is still divisible by p. Use the same residue orientation on this first nonzero level. Thus the local orientation is read on every actual edge, not on a chosen witness among many, but Eulerian balance need not persist on the sparse graph of integer roots. At center 135 and p=5 the [actual third-color triangle](https://github.com/eliottcassidy2000/math/blob/1069977722cbbc6e953542e3c7b72396187e8125/research/square_sum_ternary_depth_three_sharp_triangle_20261214.md) on roots 45,61,93 realizes the whole directed residue triangle. Scaling all square types by fourth powers acts by directed automorphisms; scaling by a square that is not fourth acts by arrow reversal. These are finite orientation/mark statements, not a matrix identification for arbitrary tournaments.

## Exact small replay

Enumerating the cone gave (arcs,directed triangles) = (3,1), (15,5), (63,35), (99,69) for p=5,13,29,37 respectively. For each unordered type pair, every sign choice gave a single orientation. The p=13 directed cycles on the nonzero faces are 1→3→9→1 and 4→10→12→4. A direct replay is to loop over x,y,z modulo p, retain nonzero cone solutions, insert the ordered type arc iff the marked pivot is a nonzero square, then check that no reverse arc exists and count directed 3-cycles up to rotation.
