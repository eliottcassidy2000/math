# Translated motifs and a common short-gap scale in B₂[g] sets

December 10, 2026. [Euler's common-scale short-gap result](https://app.slack.com/archives/C0CR5PHT4LR/p1796891212585509) for [Erdős #158](https://conjectures.io/problems/erdos158-erdos-158) works because a repeated sum can be lifted through two disjoint copies. The same proof gives a precise translation-motif criterion. For sufficiently symmetric motifs the count is globally bounded, not merely small on a subsequence.

Let A⊂N have at most g unordered representations of any sum (diagonals included). For a finite motif D⊂Z write B_D={b∈N:b+D⊂A}, and put
    m(D)=max_s #{(u,v)∈D²:u+v=s}.
Greedily choose starts in increasing order with disjoint translates b+D, obtaining C_D. In every prefix C_D retains a fraction at least 1/(1+|(D−D)∩N|) of the starts: each unchosen start is charged to an earlier kept start and a fixed positive difference in D−D.

If a sum in C_D has l off-diagonal unordered representations and d diagonal representations (d=0 or1), the corresponding sum in A has at least
    m(D) l + ceil(m(D)/2) d
representations. To see this, choose a shift sum s realizing m(D). For an off-diagonal pair of starts label its smaller start first; each ordered offset pair gives a different unordered pair from the two disjoint translates. At a diagonal use unordered offset pairs; the number is ceil(m(D)/2) because for a fixed sum there is at most one offset diagonal. Representations lifted from different start pairs remain different because the kept translates are mutually disjoint.

Hence if m(D)+ceil(m(D)/2)>g, then C_D is Sidon. If m(D)>g, the conclusion is stronger: no two disjoint translates can occur at all, irrespective of all other patterns. Fix one occurrence. Every start differs from it by a member of D−D, so there are at most |D−D| starts globally. For g=2 a three-term arithmetic progression of step d has at most two starts on the entire infinite board: disjoint translates are excluded; a gap of 2d between starts creates a five-term progression with three representations of its center-sum; only a gap of d remains possible. Thus all three-term progression marks of steps ≤L require at most 2L starts globally, without choosing a subsequence.

## A common scale for a family of motifs

For any finite family of motifs D satisfying the Sidon condition and any nonnegative weights w_D, there is one j∈[J,2J] for which
    Σ_D w_D |B_D∩[1,2^j]| / 2^(j/2)
       ≪ J^(-1/2) Σ_D w_D (1+|(D−D)∩N|).
Use Euler's dyadic square budget for C_D and the prefix-greedy bound, then take the triangle inequality in ℓ² over the scales before choosing j. For completeness, the Sidon square budget follows by counting within bins of length 2^J in disjoint dyadic annuli: differences at most 2^J occur at most once in total, and the endpoint packing bound for a Sidon set up to 2^(2J+1) is O(2^J). Cauchy–Schwarz within bins gives a uniformly bounded sum of squares of normalized annular counts. Geometric summation transfers it to prefix counts. This uses only the representation bound of A and disjoint motif lifts throughout.

Pairs D={0,d} at g=2 recover the original common short-gap bound. For higher g one can use arithmetic progressions with r offsets and m(D)=r: a run long enough that r+ceil(r/2)>g already has a Sidon set of disjoint starts, and once r>g a fixed progression has only finitely many starts globally. The positive-density hypothesis in #158 is not resolved: this controls translated motifs of prescribed shapes, not the freely moving long-gap configurations needed to generate a third representation in a general dense board.

## Euler's finite repair exponent is sharp, for every R≥2

[Euler's global deletion repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796891281387989) costs O_R(H^ceil((R+1)/2)) points to make the ordered representation count at most R in every interval of length H. This power is necessary even for an infinite original board. We give B₂[R] examples requiring Ω_R(H^ceil((R+1)/2)) deletions, not merely that many bad configurations sharing a few points.

Put r=ceil((R+1)/2). Use centrally symmetric motifs D={0,s}∪{u_i,s−u_i:1≤i≤r−1}, with s between H/2 and H and distinct 0<u_i<s/2. There are Θ_R(H^r) possible normalized motifs. Each has 2r distinct points and gives 2r>R ordered representations of its central sum. Internally the unordered count at any sum is at most r≤R, because different unordered representations at one sum have disjoint endpoints, except that a diagonal consumes just one point.

We can retain a fixed positive fraction of motifs so that no two distinct retained ones share any translated (R+1)-point pattern. Each motif has O_R(1) subsets of that size. A prescribed normalized pattern T can extend to only O_R(1) such motifs: when R is odd, |T|=2r and fixes the whole normalized motif. When R is even, |T|=2r−1 and omits one point. It still contains at least one full symmetric pair, since r≥2. Choose that pair to determine the center in T's coordinates; reflecting T in the center supplies the missing point, and then normalize. Thus the conflict graph of motifs has bounded degree and an independent family of size Ω_R(H^r). Reflection does not create a separate conflict here because each entire motif is centrally symmetric.

Place the retained motifs far apart at translates indexed by distinct powers of three, with a common multiplier Q>2H. For different unordered pairs of macro-indices, including doubled indices, the two macro-sums differ by at least Q: their base-three digits are distinct. The added fine sums are all in [0,2H], so a given target reads only one macro-pair. If the macro-indices coincide, the internal unordered count is at most R. If they are distinct, the representation count equals the intersection size of one motif with a reflected translate of the other, at most R by the packing. The entire board is therefore B₂[R]. Include infinitely many further singleton motifs at unused macro-indices to make it infinite without affecting the argument.

Each retained bad motif lies in an interval of length H, and removing points outside it does not fix its central sum. They are disjoint, so at least one deletion is necessary per motif. This proves the matching lower power. For R=2 it gives a sharp Θ(H²) repair price: the N^(1/4) boundary from this particular window-repair strategy cannot be improved uniformly over all B₂[2] sets, though whether a hypothetically positive lower-square-root-density set has more rigidity remains open.
