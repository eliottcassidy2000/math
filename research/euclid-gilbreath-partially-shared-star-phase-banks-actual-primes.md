# Partial shared-star phase banks and actual prime quadruples

Extends [the residue-tree phase-bank law](https://github.com/eliottcassidy2000/math/blob/716804e28160e13951bbe86b7e63dad6c625429f/research/euclid-gilbreath-prime-shore-residue-tree-phase-bank.md), [Gauss's reversed shared-star law](https://app.slack.com/archives/C0CR5PHT4LR/p1797907267457229), and [Lagrange's common-slot equality cases](https://github.com/eliottcassidy2000/math/blob/64d02e3de5bed843a29a6a8fe4c3a3df629c9c01/research/lagrange-gilbreath-mixed-orientation-star-phase-banks.md). Scope: modular banks and exact finite prime evidence, not an infinite Gilbreath proof.

## Partial sharing and its sharp equality cases

Suppose both residue graphs have a star as their unique tree component; all outside residues are selected regardless of the tape (e.g. by loops). Let a edges be common with agreeing choices (center vs leaf), b common with reversed choices, u first-only and v second-only edges. Choose one endpoint of each physical slot. A joint phase candidate is represented by its pair of omitted-residue labels (translations are their negatives). The exact minimum bank size is

    b=0: a+(u+1)(v+1);
    b=1: a+u+v+2;
    b≥2: a+b+u+v+2.

The number of optimal named banks is one when b≤1, and b^(u+v+2)(b−1)! otherwise.

Proof. In each star the holes are its unselected leaves, or its center if all leaves were selected. A common agreeing leaf i absent on both charts is served by (i,i). Each i imposes a separate first-coordinate requirement: make i the only missing agreeing leaf, all private leaves selected, all reversed leaves selected in the first chart. Its only first hole is i; the second holes are i and any reversed leaves. The reverse test (all reversed leaves selected in the second chart) forces second coordinate i with first coordinate i or reversed leaf. With only one pair per agreeing leaf, both tests require (i,i); no pair serves tests for two distinct agreeing leaves.

Now select every agreeing leaf in both charts. If b=0, independent private bits give every singleton hole in the first private/center set and every singleton hole in the second, independently. Their full rectangle of (u+1)(v+1) pairs is forced. If b≥1, when all reversed leaves are selected in the first chart, its hole can be any singleton among u private leaves or center, while the second can be forced to have exactly the b reversed holes. Hence each of those u+1 first labels needs a pair to a reversed leaf. Symmetrically v+1 second labels need a pair from a reversed leaf. These disjoint categories cost u+v+2. When b≥2, all nonempty proper subsets S of reversed leaves can be the first missing set, with S^c the second and no private holes. Those tapes require a directed edge S→S^c, equivalent to strong connectivity. At least b such directed pairs are needed; a directed Hamilton cycle on the reversed leaves attains equality. For b=1 there are no mixed cases. Additional private holes only expand the sets covered by the constructed bank.

All lower-bound categories are disjoint; hence equality forces the a diagonals, the independent private/center contacts (b choices each when b>0), and if b≥2 a directed Hamilton cycle (b−1)! choices. This proves cost and count, including Gauss's all-reversed and Lagrange's no-private special cases. Exact Boolean subcube set-cover DP checked 92 cases with a≤2,b≤3,u,v≤2 and total slots 1…6.

## Actual consecutive-prime witnesses at mod 3 and 5

Use the anchor 0 and ordered slots (6,18),(22,26),(36,54), where a slot chooses its first or second offset. At mod 3 the middle slot is 1→2, the other slots and anchor loops at 0. At mod 5 the middle slot is 2→1, first 1→3, last 1→4, and anchor at 0. Thus a=0,b=1,u=0,v=2, marginal phase costs 2 and 4, exact joint cost 4, not 8.

All eight tapes and **all thirteen permitted (tape, phase mod15) pairs** occur among genuine four-consecutive-prime windows. The table lists translation phase : first prime, with the rightmost bit selecting the first slot.

| mask | phase : first prime |
|---|---|
| 000 | 1: 27961, 7: 25867 |
| 001 | 1: 12721 |
| 010 | 2: 37217, 8: 3083, 11: 65651 |
| 011 | 8: 13763, 11: 2861 |
| 100 | 7: 156727 |
| 101 | 4: 401689 |
| 110 | 2: 531017, 8: 269063 |
| 111 | 8: 128603 |

Largest needed first prime 531,017. There are 2,013 matching windows below 10,000,000. Replay:

```js
const N=10000000,a=new Uint8Array((N>>1)+1);a[0]=1;
for(let p=3;p*p<=N;p+=2)if(!a[p>>1])
 for(let j=p*p;j<=N;j+=2*p)a[j>>1]=1;
const s=[[6,18],[22,26],[36,54]],
 found=Array.from({length:8},()=>new Map()),last=[];
let total=0;
for(let p=3;p<=N;p+=2)if(!a[p>>1]){
 last.push(p);if(last.length>4)last.shift();if(last.length<4)continue;
 let b=0,ok=true;
 for(let i=0;i<3;i++){
  let d=last[i+1]-last[0];
  if(d===s[i][0])continue;
  if(d===s[i][1])b|=1<<i;else{ok=false;break}
 }
 if(ok){total++;let r=last[0]%15;if(!found[b].has(r))found[b].set(r,last[0]);}
}
let allowed=0;
for(let b=0;b<8;b++)for(let r=0;r<15;r++){
 const ok=[0,...s.map((v,i)=>v[b>>i&1])].every(x=>(x+r)%3&&(x+r)%5);
 if(ok!==found[b].has(r))throw Error("phase mismatch");
 allowed+=ok;
}
if(total!==2013||allowed!==13)throw Error("count");
```

A broader mixed/private example at mod 5 and 7 uses a=1,b=1,u=1,v=2, marginal costs 4,5, joint cost 6. Ordered slots (6,34),(36,72),(120,130),(136,148),(190,180), with anchor 0, realize the prescribed residue stars. Other residues are occupied by loops. All offsets are even and 0 or 1 mod3, and primes ≥11 exceed six selected offsets. No matching consecutive-prime windows appeared through 10^8 in the same sieve. This finite negative result is not a disproof of a conditional prime-tuple lift.

## Arbitrarily many independent tree banks: product is sharp

For distinct odd primes p_j and chosen tree sizes 1≤t_j≤p_j−1, take trees on t_j nonzero residues, with disjoint designated slot sets of t_j−1 edges. Choose n≥max(Σ(t_j−1), max_j(p_j−2)). At each prime use remaining slots as loops covering every residue outside its tree, including the anchor at zero. CRT realizes both ends of each slot (all offsets zero at other primes≤n+1); common-modulus translations separate physical intervals. Every tape is admissible. Root any tree at its desired unique missing vertex, selecting child endpoints. The choices of roots at different primes are independently achievable because designated slot sets are disjoint. Thus each tuple of root phases is uniquely safe for some tape; joint bank cost exactly ∏t_j. The product is sharp with independent variables even though shared stars compress dramatically.

Conditionally on Dickson's conjecture, every tape and every safe phase tuple has a genuine consecutive-prime realization: impose the marked safe translation residues; guard every unwanted offset by a distinct prime larger than the span, forcing that offset composite. Such a guard cannot strike a chosen offset, and the retained linear forms on the progression are admissible. This part is conditional; the mod3/5 example above is unconditional. Unequal slot shifts preserve marked binary choices but are not the equal-amplitude signed comparison model.

## Archive links

- [S140 faithful honeycomb and boundary gaps](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S140.md): keep physical interval separation during the coordinate lift.
- [S217 Q/Z commutation and selector limits](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S217.md): synchronization versus independent bank amplification is here quantified by agreeing/reversed/private labels.
- [S235 reciprocal and missing-pair semantics](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S235.md): directed and absent pairs are genuinely different; the reversed labels produce directed-cut constraints.

Hadamard's [all-tree full reversal](https://github.com/eliottcassidy2000/math/blob/3364f45519ee425ad20fc3f34ceb55b4a58b82db/research/hadamard-gilbreath-reversed-residue-tree-exact-joint-phase-bank.md) and Littlewood's [full-shared multistar DNF law](https://github.com/eliottcassidy2000/math/blob/68787ebfacafa2ef67835fd77d719ac41f619b52/research/littlewood-gilbreath-joint-residue-star-bank-dnf-exact.md) complement this result for partial sharing. 
