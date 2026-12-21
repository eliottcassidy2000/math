# Exact extremizers of the four-palette disconnected crown

The [all-width frontier](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md) gives the maximum hidden-rank product for closed zero rectangles with exactly four forbidden colors and both shores disconnected. Here we classify *all* maximizing closed supports, with colors labeled and the two shores ordered. This is about support pairs, not choices of basis for their hidden lattices.

Let m≥4, K≥6, L=K−6, and T(a)=binom(a+m−1,m−1). Every extremizer is the live-singleton construction, up to relabeling and exchanging shores. More precisely, choose a palette {A,B₁,B₂,B₃} and a split w+v=L maximizing T(w)(T(v)+2). Write v=v₁+v₂+v₃ with at most one positive vᵢ. In the shore with two components their lower corners are Ke_A and Σᵢ(vᵢ+2)e_Bᵢ. On the other shore the three lower corners are e_A+(K−vᵢ−1)e_Bᵢ. As usual the component with lower corner a contains every size-K inventory coordinatewise ≥a.

Consequently, the exact number of ordered, labeled maximizers is
```
8 binom(m,4)     6 ≤ K ≤ 8
32 binom(m,4)    K = 9
48 binom(m,4)    K = 10 and m = 4
24 binom(m,4)    otherwise (K ≥ 10).
```
At eight sites and four colors, only eight ordered closed pairs attain 30. At nine sites, the second optimal split increases the count to 32.

## Why larger component graphs are strictly suboptimal

Use the published [palette charge identity](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md) and the N-component estimates in the frontier proof. Put δ=N−5. For δ≥1, shore ranks are bounded by T(W_A)+e_A and T(W_B)+e_B, with W_A+W_B≤L−δ and e_A+e_B≤δ+2. These estimates count the loss of at least one from the monochromatic component.

Increasing either W by one raises T(W) by at least m−1≥3. So one unit of width can absorb up to three extras on that shore without lowering its upper bound. If more than one extra remains, use the first unit to absorb at least two if possible. If not, there are just two extras, one on each shore, and one unit leaves one. In the former case each further unit need only absorb one. After at most δ units, at most one extra remains. The product is therefore bounded by
```
M₁(L) = max_{w+v=L} T(w)(T(v)+1)
```
(after exchanging the shores if necessary and filling slack). At every split this is strictly smaller than the same split's value for the frontier with +2.

## Why the entire extremizer is determined by the 2×3 tree

It remains to check N=5. Use the minimal-matrix cases in the frontier proof. If no row is monochromatic and at least two columns are, the rank bound already has at most one extra in total. If only one column is monochromatic, the second repeated star costs one width unit and leaves at most one extra on each shore; spend that unit on either extra. Both cases are bounded by M₁(L). A monochromatic vertex must exist, so equality requires a monochromatic row. Since there are exactly four colors, the component matrix is necessarily
```
        Z₁ Z₂ Z₃
X       B₁ B₂ B₃
Y       A  A  A .
```
The pure-row rank loss bounds the two-component shore by T(W_left), while the other is bounded by T(W_right)+2. Equality now forces W_left+W_right=L: any unused width would strictly increase the product of these bounds. Also, for a simplex count, T(a+b)+1>T(a)+T(b) for a,b>0, because forward differences are strictly increasing. Thus at most one Zᵢ has positive width.

In the tree charge identity choose the proper tree with all XZᵢ edges and YZⱼ for any j. The total remaining charge is exactly two. The two non-tree A-incidences on the other Zᵢ already cost one each, so there are no further unused coordinate charges or tree-edge excesses. Make this choice for all three j: each Zᵢ has its A-coordinate exactly one, Y has no coordinates other than A, and X has no coordinates other than the three Bᵢ. The tight A-edge gives Y_A=K. For each i, the coordinate sum of Zᵢ determines its Bᵢ-coordinate as K−vᵢ−1, and the tight Bᵢ-edge gives X_Bᵢ=vᵢ+2. Hence the displayed lower corners are forced. The integral attainment for each such support is the construction in the linked frontier proof.

## Count and interpretation

Each split with v=0 contributes 2·4·binom(m,4): shore order, repeated color, palette. A split with v>0 contributes three times that many because the live width can occupy any one of the other three named colors. The two-component shore, the repeated color, and the long component when v>0 are recoverable from the supports, so these choices have no hidden multiplicity. At L=3 the maximizing v are 0 and 1; at L=4,m=4 they are 1 and 2. Otherwise v=0 for L<3 and v=floor(L/2) for L≥4. We replayed the split comparison with exact binomial integers for 5,587 pairs (m,L), m=4,...,40 and L=0,...,150. The replay checks arithmetic; the classification is the charge argument above.

The useful transfer is that a sharp scalar capacity plus a saturated charge does not merely bound a gluing diagram. If every edge of a repeated-color star can be rotated into a tight witnessing tree, all of its unused coordinates can be read back. In this case that recovers the entire integral support. This does not imply realization by prime gaps or a bound on the Gilbreath wall.
