# The named Moore-57 pair grid determines the packet graph down to 33 internal edges

Conditional on the 90-site equality layout. Keep the named 45×45 two-packet grid with its induced edges, and the named five-anchor sets of both five-packet banks. Then **33 or more internal five-packet edges per sign** suffice to determine the graph on the five-packets and every five-packet–grid contact. No packet degrees, coverage masks, or five-packet edges are supplied. This strengthens [Euler's 40-edge test and the 27-edge test with the packet graph supplied](https://github.com/eliottcassidy2000/math/blob/4e6c0e16013c221b1ba5273b965e7f331ae5eb27/research/moore57-support90-pair-grid-freezes-packet-incidence.md). The minimal eigenword and Moore-57 itself remain open.

Use the notation of that proof: H is the named grid, K its five-packet contacts, U the two internal packet graphs and S the cross graph. The named axis traffic already [recovers both monochromatic support cycle graphs](https://github.com/eliottcassidy2000/math/blob/e019afb6773f5679d5332b6777303ebd0dbb8b90/research/weil-moore57-pair-grid-recovers-both-support-cycle-graphs.md), so the cycles need not be supplied. The [mixed grid compression identity](https://github.com/eliottcassidy2000/math/blob/d30883fce6a95cd924e81210dd31d4e77a91cbee/research/moore57-support90-cross-packet-and-grid-compression.md) gives 2e(H)=64800+25B, where B=270+2e is the cross-edge count and e the internal edge count per sign. Thus e agrees between any two completions. It is enough to treat 33≤e≤39.

## Mark the exceptional packet rows

Let p be a grid cell, and a(p) its common number of neighbors in each packet sign. This is determined by deg_H(p)=42−5a(p). Two alternative partitions of its eligible empty coordinate slots differ by at least five old blocks and five new blocks (a lost block meets any new block at most once). So every changed grid cell has a(p)≥5. Its positive defect is at least 12 and its required incoming negative weight is at least 23, in the [signed negative-source ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/fc7f36aeb5b34aaed383805ba6c02d6abcced111/abstract-concepts/moore57-mod-five-packet-edge-boundary-negative-source-pair-veto.md). Ten such cells cost at least 10·58−2·45=490, above 1320−26·33=462. There are at most nine possibly changed cells, across both signs together.

A five-packet's grid degree is 30−5a where a is its internal packet degree; its cross degree is a+3. Thus a packet whose degree changes gains five grid contacts overall or loses five. On each sign there are equally many of each, since the column totals are fixed by H. Let r be the total number of such losses across both signs (also the total number of gains). In the old completion each losing packet sees at least five of the nine possibly changed cells, and any two packets share at most one. Thus r≤2. Call a degree-preserving row special if it loses at least four grid contacts (and gains as many). Let w be the number of these rows across both signs. Its old contact set includes at least four of the nine cells. Three sets of sizes 5,4,4 or 5,5,4 have union at least 10 or 11; four size-four sets have union at least 10. Hence the only possibilities are
```
r=0, 0≤w≤3;    r=1, 0≤w≤1;    r=2, w=0.
```
All other rows are degree preserving and move at most three grid contacts. Each of their two packet coverage margins therefore loses at most three anchor labels and gains at most three. If such a row changes in U or S by k edge losses and k gains, the lost and gained block unions overlap in at least 5k−3 points and at most k². For k=1,2,3,4 these inequalities are incompatible. Call these rows ordinary: if changed they lose and gain at least five edges.

## Resolve the cross graph first

Consider the changed rows of S. Let their counts be k,l, and split the exceptional cases above so that there are at most a=2u+j exceptions on the plus side, b=2(r−u)+w−j on the minus side. Here u counts the plus losing packets, and j the plus special packets; degree increases and decreases balance on each sign, so both degree-changing endpoints on each sign genuinely occur in the changed set. For the bookkeeping below a special packet not actually changed in S may simply be dropped from w,j. Consequently k≥a and l≥b. Ordinary changed rows have at least ten distinct edited partners, so if k>a then l≥10, and if l>b then k≥10. A changed special row, with equal losses and gains, has at least two edited partners.

The ordinary rows incur old internal degree at least two. Thus k≤39+a, l≤39+b. For n changed rows of one sign, of which at most d are exceptional, at least f=max(0,2(n−d)−39) old internal edges lie inside the changed set, by summing its old internal degrees. The following three exclusions in the common-neighbor ledger are disjoint: pairs sharing an anchor, adjacent pairs, and pairs joined by an induced same-sign two-step path. The latter cost at least max(0,2f−n). The first costs at least 45 binom(q,2)+s q, with 5n=45q+s, by distributing the anchor incidences. So the remaining capacity is
```
P(n,d) = binom(n,2) − 45 binom(q,2) − s q − f − max(0,2f−n).
```
Every ordinary changed row on the opposite shore uses at least ten remaining pairs, through its old lost neighbors, with no repeated pairs. Thus P(k,a)≥10(l−b) and P(l,b)≥10(k−a). The short replay below, using only these necessary tests, leaves just two cases up to reversing signs:
1. (k,l)=(1,2): one special row on the first shore, and one packet increasing and one decreasing degree on the second.
2. (k,l)=(2,2): one packet increasing and one decreasing degree on each shore.

In case 1 call the special row R. It loses exactly one cross neighbor g and gains exactly one h. In the new completion g gains five grid contacts; their anchor coordinates on R's sign are exactly the five anchors of R. The packet R in turn gains at least four grid contacts: the lost-neighbor block of g and gained-neighbor block of h meet in at most one anchor. In the new completion none of the five contacts of g just described can also be a contact of R: such a grid cell shares a support anchor with R and would close a triangle. Thus there are disjoint groups of five and four changed cells, sharing g and R respectively. In particular they exhaust the at most nine cells.

Each of g and R is a five-packet and may contribute negative weight at most one in the signed ledger. Every other negative source hits at most one target in each group, since two in a group already have a common neighbor. The usual pair saving in the ledger is therefore at most 5·4+(5−1)+(4−1)=27: charge an ordinary source hitting two targets to its one cross-group pair. For g and R, charge the excess of their weight over half their cost on their own group to at most group size minus one, and any further excess to cross-group pairs they use. Cross-group pairs cannot be reused. The nine cells require negative cost at least 2(9·23−27), in addition to their own 9·12, totaling **468>462**. This eliminates case 1.

In case 2 every affected cross row changes degree by one. The 2×2 rectangle must delete one edge and insert the diagonally opposite edge: net degree is fixed on each shore, and changing all four entries would give even degree change in each row. The two endpoints of the deleted edge gain five grid neighbors each in the new completion. The two sets are disjoint: any common cell would have, on either axis, an anchor of the corresponding endpoint by the cross coverage identity; the cell's edge to that endpoint would close a triangle through that anchor. This would give ten changed cells, impossible. Therefore S is fixed.

## Finish the same-sign graphs and the grid contacts

With S fixed, no packet degree changes. There are at most three special rows, each requiring only a lower bound of one lost edge; all other changed rows lose at least five. If only special rows change in a same-sign graph, there are at most three vertices in the change, and a symmetric zero-diagonal difference with zero row sums on at most three vertices is zero. Otherwise write h for the number of ordinary changed rows of this sign and w≤3 for the special changed rows. Then n=h+w≥11 because an ordinary packet has ten distinct edited neighbors; at most 39 old edges give 5h+w≤78. Count at least 10h distinct pairs of other vertices from two-step paths through ordinary lost-edge centers. These pairs cannot be adjacent or share an anchor. Even without charging any paths through special centers, available pairs total at most
```
binom(n,2) − 45 binom(q,2) − s q − ceil((5h+w)/2),  5n=45q+s.
```
The replay gives strictly less than 10h throughout. Hence U is fixed. With U and S fixed, the earlier [fixed-margins twelve-cell bound](https://github.com/eliottcassidy2000/math/blob/4e6c0e16013c221b1ba5273b965e7f331ae5eb27/research/moore57-support90-pair-grid-freezes-packet-incidence.md) forbids a nontrivial K trade, which here could move only nine cells.

The connections are to two-ended port rigidity, the named signed negative-source ledger, and a shape bound on fixed margins. Counting just the number of ambiguous sites would not rule out either small cross rectangle.

~~~js
const C=n=>n*(n-1)/2;
const common=n=>45*C(Math.floor(n/9))+(5*n%45)*Math.floor(n/9);
const cap=(n,d)=>{const f=Math.max(0,2*(n-d)-39);
  return C(n)-common(n)-f-Math.max(0,2*f-n);};
const live=[];
for(const [r,w] of [[0,0],[0,1],[0,2],[0,3],[1,0],[1,1],[2,0]])
 for(let u=0;u<=r;u++) for(let j=0;j<=w;j++){
 const a=2*u+j,b=2*(r-u)+w-j;
 for(let k=Math.max(1,a);k<=39+a;k++) for(let l=Math.max(1,b);l<=39+b;l++){
  if(k>a&&l<10||l>b&&k<10||j&&l<2||w-j&&k<2) continue;
  if(cap(k,a)>=10*(l-b)&&cap(l,b)>=10*(k-a)) live.push([r,w,u,j,k,l]);
 }
}
if(JSON.stringify(live)!=="[[1,1,0,1,1,2],[1,1,1,0,2,1],[2,0,1,0,2,2]]") throw Error(live);
for(let w=0;w<=3;w++) for(let h=1;5*h+w<=78;h++){
 const n=h+w;if(n<11)continue;
 if(C(n)-common(n)-Math.ceil((5*h+w)/2)>=10*h)throw Error([h,w]);
}
~~~
