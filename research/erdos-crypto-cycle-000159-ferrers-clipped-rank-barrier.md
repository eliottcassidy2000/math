# Cycle session 3/223 — 000159: clipped Ferrers products and exact rank-method barrier

Start 157, current 159, next 160. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000159-rank-method-barrier). Read substantive proof excerpts from idea, tools (Flanders and two-order compression), programs (balanced-factor barrier), amplify (generic-line Smith potential), limits (finite-field and tiny-gap caveats). This continuation is entirely about finite/infinite-field partial matrices and tournament masks.

Let λ=(λ_1≥...≥λ_m) be a Ferrers diagram, with row i specified on the first λ_i columns, and W the vector space of its entries. An easy object is the restriction of an outer product u vᵗ to λ. For any linear map Ψ from W to matrices, consider max rank on W divided by max rank on easy objects (ignore zero maps). Define D=max{i: λ_i≥i}, the Durfee side.

**Exact infinite-field barrier:** the supremum of this rank ratio is D (for nonempty λ).

First, every generic partial matrix has a rank-D completion: select the first D rows and extend them arbitrarily. Their restriction to any prefix of at most D columns generically spans that coordinate space. For all subsequent rows, λ_i≤D, so each can be extended by a linear combination of these same D rows to fit its specified entries. The generic rank-D locus contains a nonempty Zariski-open set, also requiring invertibility on the D×D square. For any linear Ψ, the maximal rank locus is another nonempty open set; over an infinite field the two intersect (nonzero polynomial product). A rank-D completion is a sum of D outer products, and rank subadditivity proves the upper bound D. The D×D restriction is itself a linear rank map attaining the lower bound D. No conjectural arithmetic circuit consequence is claimed.

## Every named partial matrix
The exact minimum completion rank (equivalently, minimum number of clipped outer products) is
  R(A)=sum_i ( rank(A_[1..i],[1..λ_i]) - rank(A_[1..i−1],[1..λ_i]) ).
At row i, independence of its prescribed prefix from the previous prefixes forces one increase in full row rank. Otherwise extend using the required combination of previous full rows. This greedy construction attains the sum. The test is independent of unknown tails of earlier rows because those earlier prefixes contain the current prefix. It works over **every** field. A triangular staircase of side N admits exceptional rank N even though the generic rank is ceil(N/2); put 1 on the anti-diagonal and zero above it, then every completion is triangular after reversal of columns with unit diagonal.

## Exact finite-field census, no sampling
For an iid uniform staircase over F_q, process the rows at decreasing lengths L=N,N−1,…,1. Maintain current rank r of the previous rows restricted to L columns, plus accumulated minimum completion rank s. With probability q^(r−L) the new row is dependent (r'=r,s unchanged); otherwise r'=r+1,s'=s+1. Now delete the final column: r falls by one iff the rank-r' row space contains the corresponding coordinate line, probability (q^r'−1)/(q^L−1). Conditional row spaces are uniform: GL(L) acts on the surviving prefix and fixes discarded columns, preserving the history of all earlier prefix ranks and independence decisions. This supplies an exact Markov recursion, rational arithmetic and O(N³) states across layers.

Independent exhaustive replay of all complete binary matrices through N=4 agreed with the greedy formula for every triangular partial matrix. Exact rational DP then yields:
```json
[
 {
  "n": 1,
  "h": [
   "1",
   "1"
  ]
 },
 {
  "n": 2,
  "h": [
   "1",
   "6",
   "1"
  ]
 },
 {
  "n": 3,
  "h": [
   "1",
   "27",
   "35",
   "1"
  ]
 },
 {
  "n": 4,
  "h": [
   "1",
   "112",
   "702",
   "208",
   "1"
  ]
 },
 {
  "n": 5,
  "h": [
   "1",
   "453",
   "12050",
   "19018",
   "1245",
   "1"
  ]
 },
 {
  "n": 6,
  "h": [
   "1",
   "1818",
   "197023",
   "1364124",
   "526719",
   "7466",
   "1"
  ]
 },
 {
  "n": 7,
  "h": [
   "1",
   "7279",
   "3172965",
   "90503091",
   "160005795",
   "14701533",
   "44791",
   "1"
  ]
 },
 {
  "n": 8,
  "h": [
   "1",
   "29124",
   "50864484",
   "5856468348",
   "43344633270",
   "19055921020",
   "411291748",
   "268740",
   "1"
  ]
 },
 {
  "n": 9,
  "h": [
   "1",
   "116505",
   "814278300",
   "376048089060",
   "11297164891350",
   "21217357937390",
   "2281471531772",
   "11513632020",
   "1612433",
   "1"
  ]
 },
 {
  "n": 10,
  "h": [
   "1",
   "466030",
   "13030472205",
   "24090093579480",
   "2907984367311570",
   "22345061317994340",
   "10477729346358578",
   "273596489211896",
   "322363895277",
   "9674590",
   "1"
  ]
 },
 {
  "n": 11,
  "h": [
   "1",
   "1864131",
   "208496565175",
   "1542186433552965",
   "745655966477553450",
   "23086567907848284190",
   "44730458343768021422",
   "5189917056701691114",
   "32825598985845573",
   "9026066780911",
   "58047531",
   "1"
  ]
 },
 {
  "n": 12,
  "h": [
   "1",
   "7456536",
   "3335984810906",
   "98707493195562520",
   "190977853183277406735",
   "23705161919253219226160",
   "185793621175855814642988",
   "89964483772726031538672",
   "2573172340886445547791",
   "3938878193925930424",
   "252729043268634",
   "348285176",
   "1"
  ]
 }
]
```

Already N=2 the finite-field rank-method barrier differs from the infinite-field result: generic Durfee side is 1, but over F₂ the unique nonzero exceptional triple (a,b,c)=(0,1,1) requires two products. The diagonal linear map with the four linear functionals ℓ satisfying ℓ(0,1,1)=1 has rank 4 on this exceptional triple, rank 2 on every other nonzero vector, rank 0 at zero. Thus exact ratio 2 over F₂ (upper bound by two rows). The general finite-field optimal ratio beyond N=2 is not claimed.

## Connection to the cyclic tournament sessions
In session 158 the simultaneous four-axis checksum kernel of n-tournament arc differences is multiplication of a free Ferrers triangle of side N=n−6 by the octagonal Laurent polynomial P, after a coordinate shift. Hence clipped rank-one parameter forms have exact infinite-field ratio ceil((n−6)/2) **for arbitrary linear rank methods on that ghost space**, since multiplication by P is an injective linear isomorphism onto it. These are different generators from Riemann's unrestricted alternating rank-two masks. Euclid's row-space/extension-stride profiles recall why ranks of common named prefixes, rather than separate marginal ranks, drive this completion. In the integer tournament cube a linear ghost can exceed ±1, so no assertion that an arbitrary decomposition is a path of legitimate binary arc flips.

Three older sources:
- [March Vitali atom witness rank-three decomposition](https://github.com/eliottcassidy2000/math/commit/0fe23a7af9a9136ba9f9e12d6eb7965c38047024): a local witness changes rank in outside-vertex rows; here the exact incremental row contribution can be read before filling missing sites.
- [March Paley path-homology constraint ranks](https://github.com/eliottcassidy2000/math/commit/31cfe70da0dc5577239c7bfea5a6998f237d2849): forbidden faces are handled separately from allowed boundary coordinates. The partial-matrix analogue is retaining only the appropriate common prefix, not arbitrary appended values.
- [October graceful rank staircase](https://github.com/eliottcassidy2000/math/commit/cbad42bd4e8bd7371b6165ed0bbf529f105bee68): a rank deficit checks whether constrained selections can be replaced without loss. Here prefix containment gives an explicit optimal completion, not a rainbow-tree connectivity theorem.

Open targets remain open.
