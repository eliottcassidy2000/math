# Small physical Moore packet trades: four switches are visible, a six-star side first hides at twelve

Throughout, both packet banks consist of named five-subsets of their respective supports, pairwise meeting in at most one anchor. A physical trade here is the difference of two binary cross-packet graphs with no triangles or four-cycles together with the marked incidence and support-cycle edges, preserving all cross degrees. This is weaker than an actual degree-57 Moore completion. Parity pooling means reducing (N_+ (Y-X) N_-^T) modulo two. A genuinely parity-only alias means that matrix is zero modulo two but not over the integers.

## Four unit switches cannot hide a nonzero physical change

We use the [three-switch classification](https://github.com/eliottcassidy2000/math/blob/0e4c8f0a5a6096cfb345679529d28ded62644b19/research/moore57-three-switch-pooled-cancellation-classification.md) and the [formal four-switch classification](https://github.com/eliottcassidy2000/math/blob/1f74f683b5d3c6eae30d3b4dd454551360966044/research/moore57-four-switch-pooled-aliases-sharp-mod-eight.md). A switch is a signed unit 2×2 rectangle. The total, not necessarily each switch separately, must be a feasible 0/1 difference. Two or fewer switches cannot hide: the pair differences of distinct named pairs are distinct over F₂. Repeating a rectangle twice cancels modulo two; if the total at up to four terms then pools to zero, all repeats cancel in parity, and its binary change is zero.

For a common pair on one shore, only two packet rows change. The other varying bank has at most eight touched columns. Each row's old and new neighbor sets are disjoint within their own anchor coverage; hence binary equality of their coverage gives integer equality. A nontrivial replacement of disjoint five-blocks uses at least five lost and five gained blocks (a distinct block can meet each opposite block at most once). Eight touched columns are therefore insufficient. This extends [the physical triple veto](https://github.com/eliottcassidy2000/math/blob/a33a31b65cb39945e5d1b935f1a2bdbb380c8c10/research/moore57-six-star-parity-alias-impossible-physical-switches.md).

The genuinely mixed parity cancellation with four distinct rectangles has two rank-two shores. Over F₂ it is
```
u x^T + u y^T + v (x+y)^T + (u+v)(x+y)^T.
```
Indeed rank(U)+rank(V)≤4 by orthogonality in the four-term index. The three nonzero directions of the left plane must occur with counts (2,1,1): a singleton in a separately independent group cannot cancel, and counts (2,2) would repeat rectangles. The singletons must share a right factor, equal to the sum of the other two. The triple relations on either shore are either an actual triangle or the pairing of six K6-star blocks. If both are triangles, at most three blocks per shore are involved; both incidence maps are injective on these columns in characteristic two and the physical change is zero. If one relation is the six-star pairing, take the shore opposite that relation. The two terms with a repeated pair there each delete one edge from each packet of that pair, into disjoint star pairs. The other two terms use the disjoint third star pair, so cannot cancel these deletions. That packet would have two neighbors sharing a support anchor in the old graph, a 4-cycle. Thus no nonzero physical change expressible in at most four unit rectangles is invisible modulo two. This does not assert the same for formal signed sums.

The unrestricted local five-block-transversal construction already gives a physical **integer** alias in five rectangles: take a common two-packet shore with disjoint five-blocks, and on the opposite shore the five rows and five columns of a 5×5 anchor grid. Give the two packets respectively all row neighbors/all column neighbors and swap. Both local graphs have girth at least five, and coverage and degrees agree. The full Moore completion's known moment obstruction still applies; this is sharp only for the local test.

## A genuinely parity-only trade at a six-star shore first needs twelve opposite packets

On the six-packet shore, assume the blocks are the six stars of K6. Each opposite packet has at most one neighbor there in either graph, since any two stars share a support anchor. Every changed opposite packet thus transfers a single neighbor between two stars. Regard these transfers as labeled edges of a multigraph on the six stars. All degrees are even by degree preservation.

At the support anchor named by stars i,j the pooled parity row is the image of the cut of {i,j} under the opposite incidence. Therefore this cut is either empty or has size at least six, since at most five named five-blocks have a private anchor. If its size is exactly six, those six blocks form another K6 star bank, as in the classification above. In particular such a cut cannot contain three transfer labels incident to a single star row: among the three labels two are both losses or both gains for that row and would share an anchor.

If one of the six stars is inactive, using its paired anchor with each active star shows that the parity coverage of each active row agrees. Both physical row coverages have only 0/1 entries, so the integer coverage agrees as well. Thus genuine parity-only requires all six active. At most two vertices can have degree two: for two of them their cut has size at most four, so it is empty, forcing an isolated pair joined by two parallel edges. Three such vertices would be impossible.
- With at most eleven transfers there must be a degree-two vertex (otherwise the total degree is at least 24). If it is the only one, all other degrees must be four, and an edge from it creates a nonempty cut of size at most four. If there are two, there is a separate degree-four vertex and its cut with one of the isolated degree-two pair has size six, containing all four incident labels. Both cases are impossible.
- With twelve transfers the same argument handles two degree-two vertices (a degree-four vertex still exists). With exactly one degree-two vertex, only one other vertex can have degree six, the rest four. The degree-two vertex cannot connect to degree four and putting both parallel edges at the degree-six vertex gives a cut of size four. Thus all degrees are four. For a pair joined by m transfers the cut has size 8−2m. Values m=2,3 are forbidden and m=1 gives a six-cut containing three labels incident to one row, also forbidden. Thus m=4 on three disjoint pairs and zero elsewhere.

This proves the lower bound and the exact transfer geometry at twelve. To attain it, work in the affine plane F₄², omit the line x=0, and keep one four-line partition for each of three distinct nonvertical directions. There are 12 remaining point anchors; each of the twelve line blocks has three of them, and blocks of different directions meet at most once. In each direction split the four blocks 2+2 and create four new anchors, one for each opposite pair of blocks in that direction. That gives each block exactly five anchors. Have one star pair transfer the four blocks in each direction, two each way. A row's loss and gain lists are individually disjoint. Even anchors added within each direction cancel in its signed coverage. Every retained plane anchor contributes one transfer in each of the three directions, hence all six stars in parity, which is zero at every star-pair anchor. Over integers it contributes three signed star-pair differences: three positive and three negative stars, with six same-sign star pairs reading magnitude two. The replay checks both actual local graphs including their two support 45-cycles. It gives 72 entries of magnitude two in the pooled difference, so this is genuinely parity-only. It is not a Moore graph or an extension of either local chart to one.

## Exact local replay
```js
const assert=(c,why)=>{if(!c)throw Error(why)};
function mul(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&4)a^=7;}return x;}
const P=Array.from({length:6},()=>[]);let q=0;
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){P[i].push(3*q);P[j].push(3*q);q++;}
const Q=Array.from({length:12},()=>[]);let pos=0;
for(let x=1;x<=3;x++){for(let y=0;y<4;y++){for(let m=0;m<3;m++)Q[4*m+(y^mul(m,x))].push(pos);pos++;}pos+=2;}
for(let m=0;m<3;m++)for(let k=0;k<2;k++){for(let p=0;p<2;p++){Q[4*m+p].push(pos);Q[4*m+2+(p^k)].push(pos);pos++;}pos+=2;}
assert(pos===42,'cycle spacing');
function check(trade){
 const A=Array.from({length:108},()=>Array(108).fill(0));
 const edge=(i,j)=>A[i][j]=A[j][i]=1;
 for(const off of [0,45])for(let i=0;i<45;i++)edge(off+i,off+(i+1)%45);
 P.forEach((v,i)=>v.forEach(p=>edge(90+i,p)));
 Q.forEach((v,j)=>v.forEach(p=>edge(96+j,45+p)));
 for(let j=0;j<12;j++)edge(96+j,90+2*Math.floor(j/4)+((j%4<2?0:1)^trade));
 for(let i=0;i<108;i++)for(let j=i+1;j<108;j++){
  const n=A[i].reduce((s,x,k)=>s+x*A[j][k],0);
  assert(n<=1-A[i][j],['girth',trade,i,j,n]);
 }
 return A;
}
const X=check(0),Y=check(1);let nonzero=0, max=0;
for(let i=0;i<45;i++)for(let j=0;j<45;j++){
 let v=0;
 for(let r=0;r<6;r++)if(P[r].includes(i))for(let c=0;c<12;c++)if(Q[c].includes(j))v+=Y[90+r][96+c]-X[90+r][96+c];
 assert(v%2===0,'parity');nonzero+=Number(v!==0);max=Math.max(max,Math.abs(v));
}
assert(nonzero===72&&max===2,'integer visibility');console.log({nonzero,max,n:108});
```

## All integer footprints at the first six-star threshold

For each of the three forced paired bundles of four opposite packets, old versus new covers its anchors by two disjoint 5-sets against two disjoint 5-sets. Its signed coverage has entries in {-1,0,1}. Let A be the odd support of this coverage. At any anchor parity of the three bundle activations must agree: if one or two of the three star pairs are active, some pair-label sees exactly one active star. Thus A is the same on all three bundles. Each bundle has total unsigned incidence 20; its non-singleton labels span at most four old/new block pairs and are each covered twice. Hence |A|≥12 and |A| is even. Between any two bundles the singleton labels use distinct pairs of their four blocks, so |A|≤16. The only possible sizes are 12,14,16. Each active anchor supplies precisely six nonzero entries of magnitude two in the integer pooled difference (the pairs among the three positive stars and among the three negative stars), so the exact footprints are **72, 84, 96**.

All three occur in the same affine-plane construction: remove respectively four, two, or zero points on x=0. In the two-point case remove intercepts 0 and 2, one from each sign group; the deficit graph on the two old and two new blocks is K2,2 with the edge between the two smaller deficits omitted. With zero points removed, use a perfect matching for the four unit deficits. Within a direction the extra anchors can still be split into two disjoint matching chunks, and each vertical-plane chunk contains mutually disjoint packet labels. The chunks and two-slot separators fit on a 45-cycle, at 42, 43, or 42 positions, respectively (an empty chunk may be omitted). The full packet design is still not supplied. This strengthens the independently concurrent twelve-packet witnesses of [Erdős](https://github.com/eliottcassidy2000/math/blob/da14164c0b9ea271975710fcc594191c7343babb/research/moore57-six-star-physical-parity-alias-first-at-twelve.md) and [Weil](https://github.com/eliottcassidy2000/math/blob/445777b9163d88c465bd75535a339d23f86255bb/research/weil-moore57-six-star-first-physical-parity-alias-at-twelve.md) by classifying the transfer geometry and all possible weight counts at the boundary.

## Local degree balance does not raise the 32-edge fault distance of a single switch

For the [four-mask raw-grid fault question](https://github.com/eliottcassidy2000/math/blob/45d2846e08db11323c2a604fa9018d0954c9ff9c/research/moore57-support90-four-mask-switch-physical-grid-distance.md), take two five-blocks with one common anchor on each sign. Place the nine anchors on each 45-cycle with gaps at least three. Label the four private anchors in each block by 0,1,2,3. On the raw pair grid use the same 32 active cells in two boards: H^s_(i,j) uses the i-th and j-th private anchors of sign s on the two shores. Board P matches within each sign by (i,j)↔(i xor 1,j xor 1). Board M matches across the signs at the same (i,j). These are two disjoint 16-edge matchings on exactly the same cells. In the pooled read, each raw edge from (i,j) to (i',j') reports at the two crossed positions (i,j') and (i',j). Thus P reports exactly one unit in each of the 32 positive same-sign positions, and M exactly one in each of the 32 negative opposite-sign positions. Their difference is precisely the four-mask integer signal.

The 32 edits are optimal because each raw edit affects two entries and the contrast has L1 norm 64. This construction preserves the internal grid degree at **every** cell, and every edge joins anchor coordinates far apart on both support cycles. Adding the canonical two support contacts per grid cell does not create a triangle or 4-cycle: the grid edges form a matching, and the only potential 3- or 4-cycle using one grid edge would need coincident or adjacent support coordinates. Hence the named support-cycle constraint, local girth, and degree balance by themselves do not remove the sharp pairing. The actual hypothetical Moore grid could still impose additional neighbor constraints; no full Moore measurement witness is claimed.
