# Recursive coset trees are a proper family of shortest extinction words

[Lagrange's Hamilton-listing criterion](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md) says a listing p_0=0,...,p_(N-1) of a finite abelian 2-group G is a shortest single-forbidden extinction word iff 2(p_j−p_(j−1)) belongs to the translation stabilizer of the visited prefix.

Define a *recursive coset tree listing*: select an index-two subgroup H; the first half lists H, starting at zero, and the second half lists its other coset. On each half, after translation to its own first point, recursively demand a coset tree listing of H. Subgroup choices in the two branches may be different; this is more general than a single common flag.

**Theorem.** Every such listing is shortest. Their count is exactly
[
R(0)=1,\qquad R(G)=\frac{|G|}{2}\sum_{[G:H]=2}R(H)^2.
]
Moreover, every shortest listing is a recursive coset tree **if and only if G is cyclic or G≅C_2^2** (including the trivial group as cyclic).

Proof of the recurrence: first half's visited prefixes and doubled steps meet the criterion by induction. At the boundary the preceding prefix is H, and the doubled difference of any two elements lies in H. Inside the second half its local prefix is stabilized by the permitted doubled step in H, which also stabilizes the already complete first half. Thus every recursively permitted branch pair works. The first half uniquely identifies H, and the second half has |H| choices of start; no overcount. As each subtree is translated from its first point, the recurrence applies to the subgroup without any extra orientation factor.

For a cyclic 2-group of size N>1, a prefix of odd size has trivial translation stabilizer, so each of the consecutive pairs (p_0,p_1),(p_2,p_3),... differs by the unique nonzero involution t. Contract these pairs to cosets modulo t. At every boundary the criterion reduces exactly to the Hamilton-listing criterion in G/<t>, since a full union of these pairs is a full inverse image. Conversely every quotient listing can be expanded by either orientation of each pair except the first. Inductively it is a coset tree, since any quotient subgroup pulls back to a subgroup; at the bottom each pair is a two-point coset. C_2² has every listing shortest and the first two points always form an index-two subgroup after translation.

For every other noncyclic abelian 2-group, there is a subgroup of type C_4×C_2 or C_2³. In the first, encode (x,y) as x+4y. The listing 0,2,1,5,3,7,4,6 obeys the exact criterion but its first half {0,2,1,5} is not a subgroup (1+2=3 absent). The nonzero doubled differences occur at j=2 and j=6: both equal 2, and the preceding prefixes {0,2} and {0,2,1,5,3,7} are invariant under translation by 2. All other steps double to zero. In C_2³ all listings work, and choose 0,e_1,e_2,e_3 first, which is not a subgroup. Enlarge a nonrecursive listing in a subgroup H along an index-two chain: keep it on the first half, choose any shortest listing on the other translated half. The same boundary and inside-half argument proves shortestness, but its unique first-half decomposition still contains the nonrecursive subtree. This proves the classification.

## Counts

| G | Coset tree R | All shortest words (Lagrange) |
|---|---:|---:|
| C4 | 2 | 2 |
| C2² | 6 | 6 |
| C8 | 16 | 16 |
| C4 × C2 | 176 | 208 |
| C2³ | 1,008 | 5,040 |
| C16 | 2,048 | 2,048 |
| C8 × C2 | 251,904 | 374,784 |
| C4² | 743,424 | 1,259,520 |
| C4 × C2² | 9,615,360 | 314,873,856 |
| C2⁴ | 121,927,680 | 1,307,674,368,000 |

The count column is evaluated by enumerating index-two subgroups; the all-shortest column is the cited finite audit, not a new enumeration. In particular the first noncyclic mixed group already has 32 words which cannot be explained by independent recursive coset slicing.

For rank two with a≥b≥0 and a>0, write R(a,b)=R(C_(2^a)×C_(2^b)). Then
[
R(a,0)=2^{2^a-1-a},\quad
R(a,a)=3\,2^{2a-1}R(a,a-1)^2,
]
and for a>b>0,
[
R(a,b)=2^{a+b-1}(R(a-1,b)^2+2R(a,b-1)^2).
]
The factor 2 in the second term is the two nonzero index-two characters involving the shorter cyclic component; the sole character on the longer component lowers its exponent. This is the squared (branching) analogue of the earlier linear isogeny flag count, not an identification with isogenies themselves.

## Archive connections

* [Euler same-prime isogeny flags and dual-return diamonds](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/euler_same_prime_isogeny_diamonds_and_flag_counts_20261212.md) has the linear rank-two subgroup flag recurrence; splitting into independent cosets gives the square precisely.
* [S71-adjacent unnamed carrier dissection calculus](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/unnamed_carrier_dissection_20261026/CONNECTIONS.md) has the 81/27 automorphism-order control despite identical labeled triangle data, and retains boundary incidence multiplicities. Here named subtree choice rather than just a coset size fixes the recurrence.
* [THM-3324 ordered-join deletion-response Gram](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/01-canon/theorems/THM-3324-tournament-deletion-response-gram-ordered-join-compiler.md) shows an exact repeated-factor response while forgetting SCC order. Here forgetting the prefix order would not suffice for the Hamilton-listing criterion; only the verified recursive construction separates independently.

None of these group counts supplies a prime-gap certificate or an actual noncyclic physical Gilbreath tape.
