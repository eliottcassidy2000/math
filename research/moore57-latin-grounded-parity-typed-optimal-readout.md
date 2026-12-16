# Exact grounded parity codes for the twelve-packet Latin carrier

The [named full Latin carrier](https://github.com/eliottcassidy2000/math/blob/d29971b88a1e4da82d37370db9714c100800657e/research/moore57-six-star-first-parity-only-trade-six-by-twelve.md) has two direction bits in each of three marked families. Keep the owner assignment fixed for the main theorem. Use either a pooled parity question or a typed question asking whether one specific packet touches one specific star. Both are binary. Errors here are wrong answers to selected questions, not physical changes to the graph. This is a local conditional readout, not a Moore completion.

**Theorem.** For e errors and s erasures put d=2e+s+1. The sharp fixed cost for all six absolute directions is 6 at d=1 and ceil(7d/2) for 2≤d≤24. No larger d is possible with distinct questions of these types on this carrier. The optimal number of typed questions is exactly d, attained simultaneously with the optimal total. In particular one wrong answer costs eleven distinct reads, three typed and eight pooled, rather than [eighteen carries in the pure-AND model](https://github.com/eliottcassidy2000/math/blob/6995e5492b8e0d81464ffa74cdb2039b9d9800e5/research/moore57-latin-carry-one-fault-sharp-eighteen.md). The [parity-only bank](https://github.com/eliottcassidy2000/math/blob/294e918bd48d0222f4ef87833c4c7f8d5ce981f5/research/moore57-six-star-latin-optimal-noisy-parity-read-bank.md) has a different target, recovery up to reversal.

## Grounding the cut graph

Mark the six logical directions 1,...,6 with two in each family, arranged in order A,B,C,A,B,C. Add the fixed bit vertex 0. After subtracting known constants, pooled parity is x_i XOR x_j for i,j from different families, and a typed contact is x_i XOR x_0. Its constant does not affect distances. The 16 distinct pooled representatives per legal pair are the four packet-block intersections times the four choices of owners. The four distinct typed representatives per bit correspond to its two packets and its two owners; contacts with other owners are constant in this restricted model.

Two direction words differ on a nonempty subset of {1,...,6}. Codeword distance is exactly the size of that subset's cut in the query graph. All proper nontrivial cuts occur in this way, by taking the side not containing 0. Thus minimum cut at least d is both necessary and sufficient. Singleton cuts force at least ceil(7d/2) edges; at d=1 the stronger connectivity bound gives six. The cut at 0 is the common-reversal test and forces d typed questions; its capacity is 24.

## Explicit optimal banks

Let C be the seven-cycle 0,1,...,6,0 and C2 its step-two counterpart. Let G be K7 minus the three matching edges (1,4),(2,5),(3,6), and B=G plus the matching (1,2),(3,4),(5,6). The latter is a six-regular multigraph of minimum cut 6: singleton cuts have size 6, and all other cuts have at least 7 already in G (a K7 cut has at least 10, and at most three edges were deleted).

For d=1 take a spanning path with 0 as endpoint. Otherwise write d=6q+r, take q copies of B, and add a residual bank:
- r=0: none.
- r=1: (0,1),(1,2),(3,4),(5,6).
- r=2: C.
- r=3: C with (0,2),(1,3),(1,5),(4,6).
- r=4: C plus C2.
- r=5: G, removing (0,1) and adding another (1,2).

The minimum cuts for r=2,3,4,5 are respectively those values. The r=3 case only needs checking intervals in C, since noninterval cuts already meet at least four cycle edges; the exact 63-cut replay appears below. For r=1 with q≥1, each singleton gains at least 1, and the nonsingleton cuts had size ≥7q≥6q+1 without the residue. The typed degree is exactly d. For d≤24 each typed edge has multiplicity ≤4, and each ungrounded edge has multiplicity ≤8, within their distinct physical question capacities. The edge count matches the lower bound.

```js
const allowed=(i,j)=>!i||!j||(i-j)%3!==0;
const C=s=>Array.from({length:7},(_,i)=>[i,(i+s)%7]);const G=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(allowed(i,j))G.push([i,j]);
const R=[[],[[0,1],[1,2],[3,4],[5,6]],C(1),C(1).concat([[0,2],[1,3],[1,5],[4,6]]),C(1).concat(C(2)),G.filter(([i,j])=>i!==0||j!==1).concat([[1,2]])];const B=G.concat([[1,2],[3,4],[5,6]]);
let results=[];for(let d=1;d<=24;d++){const q=Math.floor(d/6);const E=d===1?C(1).slice(0,-1):Array.from({length:q},()=>B).flat().concat(R[d%6]);const Cnt={};for(let [i,j] of E){if(!allowed(i,j))throw Error("family");const k=[i,j].sort().join(",");Cnt[k]=(Cnt[k]??0)+1;if(Cnt[k]>(i===0||j===0?4:16))throw Error("capacity");}const dist=Math.min(...Array.from({length:63},(_,i)=>2*(i+1)).map(m=>E.filter(([i,j])=>((m>>i)^(m>>j))&1).length));if(dist!==d||E.length!==(d===1?6:Math.ceil(7*d/2))||E.filter(e=>e.includes(0)).length!==d)throw Error(d);results.push([d,E.length,dist]);}console.log(results);
```

## Joint matching and orientation: what one exceptional read pays for

For the [separate owner assignment problem](https://github.com/eliottcassidy2000/math/blob/20675f931fba0872deb79d436f8c8bc70d372dd7/research/moore57-six-star-owner-pair-assignment-six-reads.md), fix a named exceptional right anchor and two tested owners. The pooled integer answer is 0, 1, or 2. Over the 90 assignments and 64 orientations, the answer populations are (1152,3456,1152): the anchor selects a uniform 3-subset of the six owners. If the owners lie in the same bundle, the answer is always 1. If in different bundles, it counts two independent literals. An extreme answer therefore eliminates all 18 same-bundle assignments and pins both orientation bits *conditional on any remaining named matching*. A middle answer leaves every matching possible, but imposes a complementary-literal relation on the 72 split matchings. Thus the question is genuinely joint, but not on every branch. This is not a new optimal bound on the combined decision tree.

## Allowing AND carries cannot beat the fixed hybrid bound

A fixed bank may additionally use any cross-family AND of two signed literals (a carry), mixed arbitrarily with the parity and typed queries. Write P,C,T for the numbers of the three kinds. For each bit, average over input words the distance to the word with just that bit flipped. Summed over all six bits, the contribution is 2 per parity, 1 per carry (the other literal is true half the time), and 1 per typed read. Thus 2P+C+T≥6d. Averaging distance to the simultaneous reversal gives C/2+T≥d, because a carry detects that reversal exactly when its literals agree. Adding gives 2(P+C+T)≥7d+C/2. Hence allowing carries cannot improve the fixed cost for 2≤d≤24. In fact for even d no optimal bank uses a carry; at odd d at most two carry reads can appear in an optimal bank. These are fixed-bank bounds. They do not contradict the [ten-query adaptive one-error parity/carry decoder](https://github.com/eliottcassidy2000/math/blob/0d41ee898acfaee85c314e9fca8b5316336178e3/research/moore57-latin-mixed-parity-carry-one-error-sharp-ten.md), where query selection can depend on the transcript. The impossibility above d=24 in the main theorem concerns only the no-carry bank.
