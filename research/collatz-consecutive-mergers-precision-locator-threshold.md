# A sharp low-bit locator on consecutive Collatz merger scales

The [first double-hit product](https://github.com/eliottcassidy2000/abstract-structures/blob/a55e9f65a56cff26e354195fe9ba2bbdbfc6cf1f/concepts/cut-codes/collatz-consecutive-rails-first-double-hit.md) rules out pooling two sensitivity bits in a narrow crop, but a bit that separates no pair might still locate the scale. For consecutive actual merger orders the answer depends sharply on precision.

Fix G≥2 and the two actual rails m≡297 or 1227 (mod 1536). The 2G candidate moduli are
```
a(i,b)=m+1536i+12b,   0≤i<G, b∈{0,1}.
```
Query the lowest p bits of the ordinary remainder of individual cell products. For a relative density-one set in each rail, the bounds below hold on the entire square of side floor(sqrt(m) (log m)^(δ/4)), where δ=1−(1+log log 2)/log 2.

* p≤2: the whole square is identical across all 2G boards.
* 3≤p≤9: the two members of a scale are distinguishable, but the whole square is identical across all G scales when the member b is held fixed. No adaptive scale locator exists at these precisions.
* p≥10: the complete observational equivalence classes are exactly (b, i mod 2^(p−9)). Consequently **11 low bits locate all three scales, and 12 all five**, and these precisions are exact for the corresponding banks. A noiseless query already attains the whole partition at side ceil(sqrt m) on this density-one set.

If one complete p-bit reply can be falsely reported, three physical reads suffice for the same partition at side ceil(sqrt m)+1, and three are necessary for any nontrivial classification with one arbitrary false reply. Parity alone cannot distinguish even noiselessly in this density-one crop.

## From the Ford bound to equal quotients on *all* boards

Put L=1536(G−1)+12. If the quotient floors at m and m+L differ for any crop product x, then j m≤x<j(m+L) for a positive integer j. For m in [X,2X] and crop side N, each distinct x contributes at most N²/X choices of j, and each (x,j) allows at most L integer m, since x/j−L<m≤x/j. By [Ford's multiplication-table theorem, Corollary 3](https://annals.math.princeton.edu/2008/168-2/p01), the number of such m is
```
O( L (N²/X) N² / ((log N)^δ (log log N)^(3/2)) ).
```
Take N=floor(sqrt(2X)(log(2X))^(δ/4)). This is o(X) as G is fixed. The argument extends the [density-one single-pair crop bound](https://github.com/eliottcassidy2000/math/blob/272ac59bf1313d5fdf3623c14eb474bdac538a55/research/collatz-actual-mergers-density-one-parity-crop-gap.md): it excludes *any* crossing between the endpoints of the entire bank, irrespective of parity. Monotonicity of floor(x/a) in a makes the quotient common across every candidate at each cell. Summing dyadic blocks and restricting to either fixed positive-density rail proves the density statement there.

## What the shared quotient does and does not disclose

For fixed x with common quotient q, the difference between two reported remainders is
```
−q(1536(i−i′)+12(b−b′)) mod 2^p.
```
If b≠b′ the quantity in parentheses has 2-adic valuation exactly 2, since 1536=3·2^9 and 12=3·2². Otherwise its valuation is 9+v₂(i−i′) for distinct scales. Any differences divisible by 2^p are indistinguishable at every query, including under feedback.

Write r=ceil(sqrt(m)). Exclude the O(L sqrt X) bases in [X,2X] with r²<m+L; this is another density-zero exception since m must then lie within L of a square. Then at products r², r(r+1), and (r+1)² all boards have quotient exactly one once m is sufficiently large: the products lie between m+L and 2m. Thus the first query attains exactly the congruence partition above. For a whole-word lie, subtract each reported word from its known product modulo 2^p; all three normalized true replies are a(i,b) modulo 2^p, so majority vote works without reusing any cell. With only two adaptive queries one can always follow a first reply consistent with board A and a second consistent with board B; that path is within one lie of either. So three are necessary whenever two outputs must differ.

This is an exact three-to-five precision threshold in a literal table model, not an identification of a Platonic comparison graph or a Collatz descent argument. The [odd-table signed lifts](https://github.com/eliottcassidy2000/math/blob/272ac59bf1313d5fdf3623c14eb474bdac538a55/05-knowledge/results/simplex_tournament_mod18_20261205/ODD-TABLE-FLOWS-AND-SIGNED-LIFTS.md) give a related separation of an unmarked table entry and an additional signed label; here the new label is the scale residue at higher 2-adic precision.
