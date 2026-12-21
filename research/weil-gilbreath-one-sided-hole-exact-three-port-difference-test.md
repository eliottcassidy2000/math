# Exactly when a one-sided hole menu needs only three middle states

Extend [Parmenides's named-port budget](https://github.com/eliottcassidy2000/abstract-structures/blob/ee276d627d856745266ece7b8ce50bf305b88986/abstract-concepts/gilbreath-one-sided-holes-named-port-budget.md) beyond nonadjacent holes. Let A=[0,D] minus a nonempty hole set H⊆[1,t], with 3t≤D. Put r=min H and let ΔH be the set of positive differences of holes.

The two-output language already forms a full square. It has a three-state physical bank **iff [1,r] is not contained in ΔH**. More precisely, all such banks are {0,D,b}, with the possible b exactly
```
{ D−u : 1≤u≤r, u not in ΔH }
union
{ u : 1≤u<r, u not in ΔH }.
```
This classifies both existence and the precise placement of the third state. For example H={2,3} has adjacent holes and exactly one three-state bank, with b=D−2. For H={3,4,5} the unique third state is D−3. Nonadjacency (absence of difference 1) with r≥2 recovers the prior Fibonacci family, but is not necessary. If |H| choose 2 is less than r, three always suffice since the difference set cannot cover r distinct offsets.

## Proof

The diameter paired with a missing distance forces the two endpoints, as in the cited note. Those endpoints cover every pair except (h,D−k), h,k∈H, and its transpose. A third state must in particular realize the long distance D−r. Therefore it is either u≤r or D−u with u≤r; discard the already-used endpoints. A low choice u cannot equal r since r is a hole.

* Low state u<r: every long distance D−k is available via u+D−k in the intact upper interval. For each h≥r>u, the only possibility for the short distance h is u+h. That is available for every h exactly when no two holes differ by u.
* High state D−u: every short distance h is available. If h≤u choose D−u+h, and if h>u choose D−u−h; the latter is strictly above t since h,u≤t and h>u. The long distance D−k is available iff k−u is a surviving point, since adding that distance would leave the interval. For u≤r this holds for all k∈H exactly when u is absent from ΔH; k−u=0 is permitted.

These cases also give the list of optimal named banks whenever the budget is three. A four-or-more bank is a different optimization: high ports cover whole columns in the missing H×H square, and low ports cover a subset of its short-distance rows and a terminal interval of long-distance columns k≥u. In any proposed bank, after the high ports act, it suffices to check the least column they did not cover: all low ports usable there are usable in every later uncovered column. This gives a split set-cover formulation for the general budget, without asserting a simple closed form beyond three.

## Finite check

At D=30 and t=10, all 1,023 nonempty hole sets were replayed by testing each possible third state directly against every critical pair. The exact formula gives 246 three-port sets, by hole counts 1,…,5 respectively 10,44,100,79,13, and none for larger counts. Of the 246, **103 have adjacent holes**. This is a useful counterweight to the simpler nonadjacent sufficient condition.

The archive [live-port basis](https://github.com/eliottcassidy2000/math/blob/753294bb30f9403920e07bcf200b3750b28df3c2/research/fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md) keeps named support intersections. Here the forced endpoints leave a single rank-one residual test. The [three-hub digit census](https://github.com/eliottcassidy2000/math/blob/16f7cb50f983f4c7a9365259cfc6510fa43dc6d5/research/weil-digit-three-hubs-exact-hard-family-enumerator.md) similarly distinguishes a sparse generating condition from all viable sets; the counting variables here are hole differences, not observer digits. The [Dedekind merge-gap construction](https://github.com/eliottcassidy2000/math/blob/62a46e91a5e3a01fbc174d09bdfb990670869c0b/research/weil-language-cut-dedekind-gap-merge-versus-fresh-states.md) illustrates the other side: one fresh state suffices for every such full rectangle, independently of the surviving physical locations. None of the independent-menu results assumes a distribution of actual prime gaps.
