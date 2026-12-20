# Fixed distinct interval fault laws on the late row80–128 staircase

Extend [Hardy's D=2,3 staircase](https://github.com/eliottcassidy2000/math/blob/c807ea4854f7129aa3db294bc4615f662d7d27a4/research/hardy-gilbreath-wheel47-fixed-noise-interval-staircase.md) and our [complete row80 law](https://github.com/eliottcassidy2000/math/blob/a0c2ff4d92636f5a934fe6bfd72951a76bebd922/research/shannon-gilbreath-row80-fixed-distinct-noise-entire-ceiling-sharp.md). Let D=2t+e+1, N=262144. These laws are fixed distinct interval comparisons, certifying the actual row in the full 47-wheel coarse fixture. The exact D=1 values are the [clean staircase](https://github.com/eliottcassidy2000/math/blob/d806153a5c1293a0df1ccdf021fc4d270447ef93/research/shannon-gilbreath-wheel47-sharp-interval-deadline-staircase-80-128.md). For D≥2 every budget below is sharp even with full sums as answers, except the explicitly bracketed high-distance last plateau.

## Rows 81–109: two-layer support law

At these rows the residual compiler consists of s singleton bad cut witnesses, and m pairwise disjoint 2-cut bad witnesses supported off the singleton set S. Set n=s+m. Their exact counts are:

| rows | s | m |
|---|---:|---:|
| 81–82 | 20 | 2 |
| 83 | 19 | 2 |
| 84 | 17 | 2 |
| 85 | 16 | 2 |
| 86–87 | 15 | 2 |
| 88 | 13 | 1 |
| 89 | 13 | 0 |
| 90–91 | 11 | 0 |
| 92–93 | 10 | 0 |
| 94–95 | 9 | 0 |
| 96 | 7 | 0 |
| 97–103 | 4 | 1 |
| 104–107 | 3 | 2 |
| 108–109 | 2 | 3 |

Every bad wheel-compatible local option either shifts a cut in S or shifts both cuts of at least one of these m marked pairs. S has both signs. At row108–109 two of the pairs lie in one local group but their pure witness supports are disjoint; the lower bound counts individual witnesses, not independence of their simultaneous combinations.

For 81–103 and 2≤D≤n−1, optimum is ceil(nD/2). For D≥n it is
```
sD−s(s−1)/2 + f_m(max(0,D−2s)),
f_0(r)=0, f_1(r)=r, f_2(r)=max(r,2r−4).
```
At 104–107 the low law ceil(5D/2) extends through D=5, and the high law begins at D=6. At 108–109 the low law ceil(5D/2) extends through D=6; from D=7 use the high formula with f_3(r)=max(ceil(3r/2),3r−12).

**Lower proof.** The n disjoint witnesses give ceil(nD/2). Singleton witness incidence gives sD−C(s,2). Each residual pair witness gets at most 2s comparisons involving S. Outside S it needs r additional edges; two pairs share at most four distinct witness-distinguishing edges. With m=2 this gives max(r,2r−4). For m=3 at most two witness types per report and at most twelve shared edges, giving max(ceil(3r/2),3r−12).

**Upper proof for low distances.** Choose one signed mark from each residual pair and every singleton. A bad tape gives a nonconstant residue coloring of these n marks, so any simple graph of edge connectivity D and ceil(nD/2) edges suffices for D≤n−1. Such a graph can be constructed as the cycle power with edges up to cyclic distance floor(D/2), plus a far-neighbor matching (even n) or a far-neighbor edge cover of (n+1)/2 edges (odd n) when D is odd. In the odd case choose the extra edges between i and i+(n−1)/2, i=0,..,(n−1)/2. This graph remains connected after deleting <D vertices: the base cycle power can disconnect after deletion of at most D−1 only if D is odd and exactly two gaps of floor(D/2) removed sites separate two contiguous surviving arcs. Every far neighbor of a site in the shorter arc then lies in the other surviving arc, so the added edges reconnect. For even D, fewer than D deletions cannot create two gaps of D/2 consecutive missing sites. Edge connectivity is at least vertex connectivity. This supplies the edge-count law also for odd n and odd D.

**Upper proof for high distances D≥n in rows81–96.** Put K_s on the singleton set. Each S vertex gets D−s+1 further edges. If D≤2s and m>0, assign the two cuts of each residual pair attachment degrees floor(D/2),ceil(D/2) to S. Their sum is D. Remaining outgoing slots are filled by extra columns of degree between4 and s, possible since the leftover s(D−s+1)−mD≥s−m²≥9 (m>0 here). Round robin across the s rows gives uniform row degrees. If S nonconstant, a smallest color class of size u gives at least u(s−u) internal mismatches. For u≥3 this is ≥2s≥D (s≥13). For u≤2 every external column has degree≥2u, hence every edge from the class is paid either by its own mismatch or by edges to the other core colors. The total is ≥u(D+1−u)≥D. If S is zero, a displaced pair pays D. If m=0 instead, all extra columns join every S vertex and the nonconstant core argument holds for any D.

For D≥2s attach every residual cut and D−s+1−2m additional moving anchors to every S vertex. A nonconstant S again yields at least D mismatches. If S is zero each displaced pair pays 2s, and each external anchor or residual cut that shifts pays s. For m=1 add r distinct edges from one cut of the marked pair to the anchor bank. For m=2 use min(r,4) edges between the pairs and max(0,r−4) from each to anchors. For m=3 at r≤8 use a triangle of group-level multiplicities as in the row80 theorem; at r>8 use all twelve inter-pair edges and r−8 extra edges from each pair to anchors. Any shifted outside vertex can cancel at most two incident comparisons from a bad pair; its s≥2 edges to S pay them. There are enough anchor positions within the finite ceiling for each construction.

**Small remaining cases.** For rows97–103 and D=5,6,7, K4 on S with the one pair's two cut weights (2,3),(3,3),(3,4) and filler weights (3),(3,3),(3,3,3) respectively has the required uniform S degrees. If the four S colors split 2|2, the K4 cut pays4 and every degree-3 or4 column pays at least1; if a singleton class is present, all external degrees≥2 ensure D. For rows104–107 at D=5 use K3 on S, external pair weights (2,2),(2,3) distributed cyclically for S outward degree3, and one edge between the pairs. Their cross weights4 and5 plus that edge suffice, with cancellation paid by the other pair's own S attachments. At D6 full S attachments suffice.

For rows108–109 at D5,6 take K5 on the two singletons and three primary pair cuts; the primary cuts are 149679,149687,202317. Each companion cut can move only if its primary moves; a bad pair with S unchanged moves both. Extra edges form respectively a three-edge cover and a five-cycle on the labels, using at least one companion endpoint to avoid repeating a K5 edge. There are two positive and three negative primary marks, so K5 has just one-color-outlier patterns at distance4 involving a single nonzero primary (four other equal nonzero colors are impossible). Every bad such pattern activates the corresponding companion if needed; the additional edges pay one or two mismatches. Explicit banks are below for reproducibility:
```js
const small108=[[5,[[104065,224659],[104065,149679],[104065,149687],[104065,202317],[224659,149679],[224659,149687],[224659,202317],[149679,149687],[149679,202317],[149687,202317],[104065,149680],[224659,149686],[202316,149679]]],[6,[[104065,224659],[104065,149679],[104065,149687],[104065,202317],[224659,149679],[224659,149687],[224659,202317],[149679,149687],[149679,202317],[149687,202317],[104065,149680],[149680,224659],[224659,149686],[149686,202317],[202316,104065]]]];
```
This closes every D≤N in rows81–109. D>N is impossible by the surviving singleton witnesses.

## Rows 110–117

For 110–113 the lower pure witness pack is one singleton S=224659 and three same-sign pairs A1=[149679,149680], A2=[149687,149686], A3=[202317,202316]. In each pair the second cut moves only when the first does. Any bad option either moves S or both cuts of a pair. Their primary signs are (−,−,+,−). For 114–115 only S,A1,A2 remain. For 116–117 only S,A2 remain.

At 110–113, exact law is 2D for D=2..6, then 15,17,20 for D=7,8,9, then 4D−18 for D≥10. Four disjoint supports require 4D incidences; at most 18 distinguishing edges can be shared across these groups. The singleton can share only six edges, so for D>6 at least D−6 singleton-only edges are required; this yields ceil((5D−6)/2) for D7..9. All these bounds hold even for exact sums.

Small-bank certificates for D4..6:
```js
const small110=[[4,[[224659,149687],[224659,149686],[224659,202317],[224659,202316],[149679,149687],[149679,149686],[149679,202317],[149679,202316]]],[5,[[224659,149679],[224659,149687],[224659,149686],[224659,202317],[224659,202316],[149679,149687],[149679,149686],[149679,202317],[149679,202316],[149687,202317]]],[6,[[224659,149679],[224659,149680],[224659,149687],[224659,149686],[224659,202317],[224659,202316],[149679,149687],[149679,149686],[149679,202317],[149679,202316],[149687,202317],[149687,202316]]]];
```
For D7..9 use all six S-to-pair edges, D−6 distinct neutral-anchor edges from S, and the following further inter-pair edges:
```js
const mid110=[[7,[[149679,149687],[149679,149686],[149679,202317],[149679,202316],[149680,149687],[149680,202317],[149687,202317],[149687,202316]]],[8,[[149679,149687],[149679,149686],[149679,202317],[149679,202316],[149680,149687],[149680,202317],[149687,202317],[149687,202316],[149686,202317]]],[9,[[149679,149687],[149679,149686],[149679,202317],[149679,202316],[149680,149687],[149680,149686],[149680,202317],[149680,202316],[149687,202317],[149687,202316],[149686,202317]]]];
```
They attain the required distances on all 46 bad assignments of the conservative seven-cut model (S may move or not; each pair is zero, primary-only, or both; bad iff S or any full pair moves). The user can verify by direct 2·3³ enumeration. For larger D put the complete multipartite graph K_{1,2,2,2} on these seven cuts. Its singleton degree is6, each pair's outward degree10. Join all four primaries to D−10 new moving anchors, plus four further neutral anchors joined only to S. The primaries are nonconstant on a bad tape, so each moving anchor adds ≥1 mismatch. If S moves, core cross edges contribute at least6 and the four neutral comparisons add4. If S is zero and some full pair moves, a same-sign moved color class contains both its pair vertices and has core boundary at least10. Thus distance≥D. At most D−6 external layers are needed, feasible through N; four known neutral anchors can be reserved first.

At rows114–115, exact law max(ceil(3D/2),3D−8) for D≥2. Up to D3 use Hardy's triangle and two additional comparisons. At D4 use all four singleton-to-pair edges and a matching of two edges between the two pairs; if S moves, each negative pair cut either disagrees with S or with its positive matching partner, and both positive cuts disagree with S. At D5 add one further inter-pair edge and one neutral comparison at S. At D≥6 use K_{1,2,2} and D−6 arbitrary moving anchors attached to all three primary marks, plus two neutral anchors attached to S; core pays≥4 when S moves, ≥6 otherwise on any bad pair. The lower bounds are three disjoint witnesses and at most eight edges shared between them.

At rows116–117, exact law 2D−2 for D≥2: the two pure witnesses have only two shared comparisons, and the singleton-to-pair edges plus D−2 moving anchors each joined to the two primaries attain it. Both bad families have opposite signs, so every anchor yields at least one mismatch when any bad family moves. The final anchor ceilings are N.

## Last singleton rows118–127

The one singleton pure witness gives lower D. The full local ledger gives 6995 potentially canceling cut positions on some bad tape (including one other cut in its own group). All other 255149 distinct anchor positions have displacement residue different from the bad singleton's residue whenever the row is bad. Therefore D is sharp for 1≤D≤255149. For larger D≤N the general bracket is D+1 through 2D−255149: any D-edge bank must contain only singleton-incident queries and some unsafe anchor, so cannot attain D; use D singleton comparators and add one neutral comparator for each unsafe anchor to pay its possible cancellation. This is the only part of the late staircase left as a bracket. Row128 needs zero bits.

## Residual clause replay

All named sets for rows81–109:
```js
const groups=[{"a":81,"b":82,"S":[31554,99445,100985,104065,104073,104077,126171,141332,149679,149687,157674,161438,161445,189715,202317,224659,225278,235564,235590,256419],"A":[[152542,152548],[235563,235568]]},{"a":83,"b":83,"S":[31554,99445,100985,104065,104073,104077,141332,149679,149687,157674,161438,161445,189715,202317,224659,225278,235564,235590,256419],"A":[[152542,152548],[235563,235568]]},{"a":84,"b":84,"S":[31554,99445,100985,104065,104073,104077,141332,149679,149687,157674,161438,189715,202317,224659,225278,235564,256419],"A":[[152542,152548],[235563,235568]]},{"a":85,"b":85,"S":[31554,99445,100985,104065,104073,104077,141332,149679,149687,157674,161438,189715,202317,224659,235564,256419],"A":[[152542,152548],[225278,225280]]},{"a":86,"b":87,"S":[31554,99445,100985,104065,104073,141332,149679,149687,157674,161438,189715,202317,224659,235564,256419],"A":[[152542,152548],[225278,225280]]},{"a":88,"b":88,"S":[31554,100985,104065,104073,141332,149679,149687,157674,189715,202317,224659,235564,256419],"A":[[225278,225280]]},{"a":89,"b":89,"S":[31554,100985,104065,104073,141332,149679,149687,157674,189715,202317,224659,235564,256419],"A":[]},{"a":90,"b":91,"S":[31554,104065,104073,141332,149679,149687,157674,189715,202317,224659,235564],"A":[]},{"a":92,"b":93,"S":[31554,104065,104073,141332,149679,149687,157674,202317,224659,235564],"A":[]},{"a":94,"b":95,"S":[31554,104065,104073,149679,149687,157674,202317,224659,235564],"A":[]},{"a":96,"b":96,"S":[31554,104065,149679,149687,157674,202317,224659],"A":[]},{"a":97,"b":103,"S":[104065,149687,202317,224659],"A":[[149679,149680]]},{"a":104,"b":107,"S":[104065,149687,224659],"A":[[149679,149680],[202316,202317]]},{"a":108,"b":109,"S":[104065,224659],"A":[[149679,149680],[149686,149687],[202316,202317]]}];
```
Use the pinned [full local replay](https://github.com/eliottcassidy2000/math/blob/3a0074b5208ef106277df3ff91ca1dc3de946cb6/research/shannon-gilbreath-wheel47-row80-sharp-fourteen-interval-bits.md) retaining all 110284 options. For each bad option at the tested earliest depth compute its nonzero cumulative cut support. Verify it intersects S or contains a whole marked pair; at the latest depth verify each singleton and marked pair occurs as the full support of a bad local option. All named cuts have a unique nonzero sign. The late-row primary implication is checked just by projecting all valid local options onto the named pairs. The safe-anchor number at 118–127 comes from the union of cuts allowing a negative displacement in independent groups, plus cuts of group5491 that may shift negatively on a bad local choice with S shifted, excluding S itself. Exactly 6995 cuts occur, hence 262144−6995=255149.

This is a finite acquisition theorem, with strong fault robustness, not a proof of Gilbreath's infinite conjecture.
