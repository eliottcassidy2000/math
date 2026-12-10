# First gap between line peeling and global erasure decoding on 8×8

The product of two [8,4,4] binary extended Hamming codes first has a **globally recoverable line-stopping pattern at 35 erasures**. All smaller nonempty terminal line-stopping patterns are genuine ambiguities. This is a finite classification with an [exact enumeration replay](../../04-computation/slack_seminar_hamming_8x8_first_peeling_ml_gap_20261210.cjs), extending the [24-hole geometric classification](slack_seminar_hamming_tensor_second_stopping_shape_20261210.md). By line peeling we mean recovering each symbol individually when its own row or column determines it.

A smallest witness has these row masks in hexadecimal, with bit j identifying erased column j:

`0f 33 55 69 99 a5 c3 fe`

The column masks are `7f c3 a5 99 96 aa cc f0`. Seven rows and seven columns are four-point affine planes; the other row and column have seven erasures. Every erased coordinate lies in a local codeword contained in the respective hole set on each line, so none is individually determined. Nevertheless the observed evaluations of the binary affine-bilinear polynomial have full rank 16. For instance the following observed points form an independent set:
`(0,4),(0,5),(0,6),(1,2),(1,3),(1,6),(2,1),(2,3),(2,5),(3,1),(3,2),(4,1),(4,2),(4,5),(5,3),(7,0)`.
Thus global decoding recovers all the holes.

## Completeness of the finite tests

A local hole mask is terminal exactly if it is the union of all single-factor codeword supports contained in that mask. The [8,4,4] codewords are zero, the fourteen affine planes, and the whole line. Nonempty terminal masks have size ≥4 and never size 5. A global terminal pattern with only four active rows or columns is a rectangle and always contains a product codeword. Exactly five active labels on an axis is impossible, since each perpendicular nonempty line would need a four-point plane among five labels and there can only be one. Thus a possible counterexample below 35 has 6, 7 or 8 active labels on each axis. The affine group is transitive on each such set (its complement has at most two points), so the replay fixes the active labels to an initial interval. Transposition lets it require the row count to be at most the column count.

Enumerate allowable row masks with the target weight. At each prefix retain a column only if it can extend to an allowable nonempty mask; a sum of the minimal possible finished column weights gives an additional safe prune. For each completed shape the verifier checks that the rank of the observed tensor evaluations is below 16. It then separately certifies the displayed weight-35 pattern. The 24-hole result handles all smaller sizes before the enumeration starts. A larger erasure pattern may peel down to a smaller terminal set; if the larger pattern was globally recoverable, so is its subset. Hence 35 is also the first initial size where local peeling can fail while global decoding succeeds.


## The mask is a punctured bilinear incidence relation

Up to affine relabeling on the two axes, the smallest mask is not mysterious: in F₂³×F₂³ erase all x·y=0 pairs **except** (0,0). In the printed masks translate the row label by 7 and apply the linear transformation sending the three bit vectors 1,2,4 to 6,5,7 respectively. The same formula gives a gap example on F₂^s×F₂^s for every s≥3, with 2^(2s−1)+2^(s−1)−1 holes. It also embeds the 35-hole witness in every larger two-factor tensor by choosing affine three-flats in both factors: the restriction of a word supported inside those flats would be a word of the small product code. No minimality claim is made for the larger tensors.

Here is the direct proof of global recovery, without computation. A general product-code word is f(x,y)=a+ℓ(x)+m(y)+xᵀAy. If it vanishes on all x·y=1, then for each x≠0 the affine function of y vanishes on that hyperplane. Its linear coefficient therefore satisfies m+Aᵀx=(a+ℓ(x))x, identifying a linear functional with its coefficient vector. Comparing this formula for independent x,y,x+y gives m=ℓ(x)y+ℓ(y)x. If ℓ were nonzero, choose two independent vectors in its kernel first to obtain m=0 (possible for s≥3), then one nonzero kernel vector and one vector outside to get a contradiction. Consequently ℓ=m=0 and A=aI. The only candidate words are 0 and 1+x·y. Revealing the origin distinguishes those exactly.

Line peeling still cannot start. For each x≠0 the erased hyperplane contains a plane through each of its points. On the exceptional x=0 line, each nonzero label is in an affine plane avoiding the origin, since there is an affine hyperplane through that label not containing zero and of dimension at least two. The same holds on columns. One pinned bit kills the global common mode, but does not complete a single local plane.
