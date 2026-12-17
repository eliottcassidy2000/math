# Complete fault budget for fixed XOR pools on the width-thirteen four-gram report

Extend [Hardy's sharp raw-slot erasure bank](https://github.com/eliottcassidy2000/math/blob/867acca633a31989d9ba1145d10c37864f799a6f/research/gilbreath-width-thirteen-sharp-fixed-erasure-slots.md) and distinguish the [mixed raw-sensor limits](https://github.com/eliottcassidy2000/math/blob/5e122be135ba78f7e5de1685763acf8cb34ca513/research/gilbreath-width-thirteen-mixed-sensor-sharp-fault-budgets.md). Here one *report* is the XOR of record-chosen threshold bits on any nonempty subset of the five hidden slots 5 through 9. The subsets are fixed in advance and distinct. A fault corrupts or erases a pooled report, not a raw gap shared by several pools. This deliberately permits a stronger sensor than a single physical-gap read.

For two candidates with different first failure set each differing slot's threshold to its smaller candidate value (unchanged slots use a constant bit). The two threshold vectors differ on the support of their unequal positions. The 36 exact templates in the [pinned source](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md) have exactly the following six support masks, reading slots 5,6,7,8,9 from low to high bit:
     
    D = {17,20,24,28,30,31}.
     
All six are realized by the common-wheel pairs below. No claim is made that these are actual consecutive-prime windows.

**Theorem.** For minimum Hamming distance d≥1 between pooled reports of candidate tapes with different first failure, the exact minimum number of distinct fixed pools is
     
    m(d) = ceil((3d−1)/2)  for 1≤d≤11;
           3d−17          for 12≤d≤16;
           impossible     for d>16.
     
In particular one erasure costs 3 pools, one lie costs 4, and one lie plus one erasure costs 6. Two lies cost 7 pools. In general use d=2·lies+erasures+1. For example one-lie protection uses masks 4,9,13,16, i.e. {7}, {5,8}, {5,7,8}, {9}.

### Proof: the six failure supports become the six vertices of a complete graph

Send a pool mask x to its evaluation word (x·δ) indexed by δ∈D. The supports sum to zero over F₂ and have rank five (successive XOR differences give the five coordinate bits). Thus evaluation bijects the 32 masks with the even-weight words on six vertices. Pool zero is prohibited. The complements, i.e. the *miss sets*, are therefore exactly the empty set, the fifteen two-element sets, and the fifteen four-element sets. The all-six miss set is excluded. A bank of m disjointly named sensors attains distance d iff each vertex belongs to at most m−d miss sets.

For m≤16, every bank has total miss incidence at least 2(m−1), since all but at most one member are nonempty even sets. Above 16 the minimum is 30+4(m−16). Comparing with 6(m−d) gives the bounds. For d≤11 take the empty miss and the first m−1 edges of the complete graph, ordered matching by matching in a one-factorization. Maximum degree is ceil((m−1)/3)≤m−d. For d≥12 take the empty miss, all edges, and four-sets complementary to the edges of d−11 full disjoint perfect matchings. This adds 3(d−11) sensors and gives each vertex exactly 5+2(d−11)=m−d misses. One-factorization is explicit: label vertices ∞ and Z/5, and in matching t use {∞,t}, {t−1,t+1}, {t−2,t+2}. Finally the entire admissible pool set gives precisely sixteen separating reports for each nonzero support, so no larger distance is possible.

The tetrahedral XOR viewpoint explains why specifying one bit independently is not enough: the combined evaluation has one linear parity relation among six failure cases. Here its consequence is literal, not an analogy: a pool can miss two named cases exactly when its mark is their edge.

### Common-wheel witness replay

```js
const W=[[24,[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12]],[28,[[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2],7,6]],[20,[[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1],8,6]],[30,[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1],7,5]],[31,[[1,2,4,8,16,2,4,8,75,16,2,4,8],[1,2,4,8,75,16,2,4,8,16,2,4,8],6,4]],[17,[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4]]];
const rec=a=>JSON.stringify([a.slice(0,4),a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);
const off=a=>a.reduce((b,x)=>(b.push(b.at(-1)+2*x),b),[0]);
function d(a){for(let i=0;a.length;i++){if(a[0]!==1)return i;a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}return 13;}
for(const [s,[a,b,x,y]] of W){
 const m=[5,6,7,8,9].reduce((z,k,i)=>z+((a[k-1]!==b[k-1])<<i),0);
 if(m!==s||rec(a)!==rec(b)||d(a)!==x||d(b)!==y||x===y)throw Error("witness");
 const U=[...new Set([...off(a),...off(b)])];
 if(U.length>=29||[2,3,5,7,11,13,17,19,23].some(p=>new Set(U.map(x=>x%p)).size===p))throw Error("wheel");
}
```

Related design tests: Petersen deletion seams distinguish one cut from the joint partner state; the K₄ XOR gate distinguishes switching data from a full tournament; the rectangular residual sensors distinguish two physical checks from their common linear span. The fault claim here is only for independent pooled-report faults in the stated wheel model.
