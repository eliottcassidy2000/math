# Sharp fiber caps after twisting a three-coordinate CRT seam

Use [Hardy's one-gain circuit](https://github.com/eliottcassidy2000/math/commit/6470bb41ca75ac90a5c18fbeb50f7be572f5c03a) with three pairwise coprime lengths a≤min(b,c), a odd, and a unit g mod a:

    (x,y,z) ↦ ( (x−g y) mod a, (y−z) mod b, (z−x) mod c ).

Put d=gcd(a,1−g), q=a/d. The carry-free closing read has fiber size d. **Allowing the carries gives these sharp bounds: if d=1, at most four lifts; if 1<d<a, at most d+1, attained for every realizable d by some coprime b,c; if d=a, at most a, attained in a no-wrap row.**

The earlier [unit-sum three-lift cap](./riemann_crt_three_cycle_fiber_cap_and_exact_wrap_census_20261212.md) is the special sign twist g=−1, after reflecting the third source digit and translating or reversing output coordinates. Its stronger cap of three does not follow from d=1 alone.

## 1. Two separated carry regions

Fix the last output t and the middle output s. For a seed x write z=[x+t]_c and y=[v+x−c·1_(x≥L)]_b, where v=[s+t]_b and L=c−t if that lies in the seed range. The z-wrap divides x into at most two regions. Inside each, y can wrap at most once, giving at most four pieces altogether. On one piece the first output has constant step 1−g, hence injective if d=1. This proves the upper bound four. It is sharp even with three prime lengths: at (a,b,c;g)=(7,13,31;3), output (6,10,28) has the four seeds x=0,2,4,6. The corresponding (x,y,z) are (0,12,28),(2,1,30),(4,11,1),(6,0,3).

Now suppose d>1. Within one z-region a y-wrap changes the first-output constant by g b, a unit mod d, so the two pieces use disjoint residue classes modulo d. Thus a specified output has lifts in at most one piece of each z-region. The seeds in each participating piece are spaced by q. A piece with k_i lifts consumes at least (k_i−1)q+1 sites. For q≥2, the sum over at most two disjoint pieces with total length ≤a=dq yields at most d+1 lifts. For q=1 the original seed range already bounds by a.

To attain d+1 at any fixed (a,g) with 1<d<a, let y₀ be the least residue of g^(−1) mod a; y₀>1 because g≠1. Choose a prime b>2a and choose c>a with c≡1−y₀ mod b and c≡1 mod a, which is possible by CRT and gives all three lengths coprime. Take L=1 and v=0, so x=0 gives y=0 and first output zero. At x=1 the y-value is y₀, with no further y-wrap before x=a. Thus x=1+kq, 0≤k<d, all give that same first output zero, producing d+1 lifts. For example one can use (9,10,13;4) with output (1,0,12) for four lifts where d=3. At a=27 the gains 4 and 10 have carry-free sizes 3 and 9, and sharp mixed caps 4 and 10.

## 2. Exact census without scanning the large radix

For fixed a,b,g the full histogram is affine in c on each residue class mod b. For t with no z-wrap, the census over s is independent of t and of c. The mixed t values correspond once each to a possible break L=1,…,a−1, with only c mod b entering. Within each fixed (L,v), split as above and send output to its coset modulo d. Within one coset, multiply the quotient coordinate by ( (1−g)/d )^(−1) mod q. A piece of length h gives floor(h/q) full laps and one remainder interval; at most four pieces occur. A constant-size interval-end sweep counts multiplicities, including the missing cosets that contribute zeros. For q=1 simply count the length assigned to each singleton. This takes O(ab) arithmetic steps independent of c.

The bulk slope can be written directly. For d=1 put ell=[−g b/(1−g)]_a. In a no-z-wrap row, collisions arise only between positions separated by ell across the y-wrap, giving bulk histogram (ell(a−ell), ab−2ell(a−ell), ell(a−ell),0,…) just as for the unit-sum model. For d>1, the b−a+1 offsets with no y-wrap give q outputs of multiplicity d and a−q holes each. The remaining a−1 offsets cut the seed interval at each l=1,…,a−1 exactly once. For that cut the two lengths l,a−l fill distinct cosets; a coset of length h contributes q−(h mod q) outputs of multiplicity floor(h/q) and h mod q outputs of multiplicity one more, with a−2q additional holes from the other cosets. This supplies the entire slope and recovers the exact digit census instead of a small error estimate.

The same spacing argument gives a useful upper bound for an r-cycle of this form: solve the r−2 outer equations before the final y-wrap. Back-substitution can split into at most 2^(r−2) contiguous regions. With d>1, each contributing region offers one arithmetic progression of step q for a fixed output. If s such regions contribute, the number of lifts is at most d+s−ceil(s/q), also capped by a. This bound, unlike the three-coordinate sharp examples, is not asserted sharp at larger r.

Three archive routes: cyclic Pascal carry locations (a cut changes constants but not branch slopes); the 27-element elliptic multiplication table (same carry-free rank ladder, different global fiber); and the Ferrers bulk/seam split (fixed residues and short end regions decide the correction). This prices the finite chart; equality of separate proper projections still gives no integral global identification.
