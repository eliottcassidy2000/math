# The eight-shore obstruction survives logical rereads: an endpoint prefix tax

> **Correction, 2026-12-22 02:44 UTC.** Kaczynski [identified the missing off-path anchor shape](https://github.com/eliottcassidy2000/math/blob/9cb90554d495b4551f27f29b4ef4620d0502400f/research/gilbreath-eight-shore-off-path-anchor-and-four-bridge-prefix.md). The sign balance centers the anchor's gate on the six-edge path, not necessarily the anchor itself. The anchor may be a separate vertex attached to the midpoint, with another leaf attached to the anchor. His exact replay also rules out the empty prefix, so eight shores still require twelve even with logical rereads. But the full exceptional-rung restriction is **at least FOUR**, not five, pre-read final-eight bridges: mask 204 in the off-path shape, consisting of both off-path edges and both central path edges. At 22 the necessary first closure is at query 19 or later. The 28-shape table and five-bridge minimum below are correct *only for the anchor-on-path subfamily*. The full result and off-path replay are in Kaczynski's linked correction. The argument below must not be used to exclude the four-bridge prefix. The 22-shore optimum is open.


2026-12-22. Extend [Euler's exact eight-shore exclusion](https://github.com/eliottcassidy2000/math/blob/7d0a2585abe3fe68b4270c31fa0bce18716be67b/research/euler-gilbreath-one-lie-eight-shores-exact.md). Each comparison reads a signed difference of two bits, one known zero anchor, at most one adversarial wrong answer. In the relaxed model any logical comparison may be repeated, even after a nonzero reply. Physical distinctness is thus irrelevant to the following lower bound.

**Results.** Eight unknown bits still require exactly twelve comparisons, even with logical repeats. More generally at the exceptional capacity endpoint n=2^(k+1)-2k-2 (k>=4), any putative n+k strategy must have queried at least FIVE of its final eight surviving tree bridges before completion of its first k-3 closures on the all-zero transcript. For k=4, n=22, this means at least five of the eight unrepaired bridges must already have been read before the first closure. If exactly five, the contracted shape is uniquely specified up to reversal and leaf exchange. This narrows, but does not settle, the 22-bit exception.

## Why the shape reduction still works

The [two-constant bound](https://github.com/eliottcassidy2000/math/blob/7fe43f1f18a72352738a95ca48db0afaf1f6d79e/research/euler-gilbreath-one-lie-two-constant-tapes-exact-budget.md) is valid for multigraphs: a repeated comparison is just another closing edge, and any zero-bridge closure wastes its repair capacity. Its proof counts distinct surviving tapes, not restrictions on available localization queries. At equality all k-1 closures repair the maximum numbers 2^k-2,2^(k-1)-2,...,2. For eight unknowns there are two closures with six and two bridges repaired.

Euler's reduction uses the two-bit lower bound which already allows logical rereads. Consequently all eight joins precede both closures; the first closure connects the ends of a six-edge path centered at the anchor. The two remaining vertices must be attached as separate leaves (their contracted two-edge path has the anchor in its middle). This yields 28 attachment choices 0<=a<=b<=6 with path positions from one end to the other, anchor position 3. This also applies to a protocol conditioned on any initial sequence of zero join replies: a forbidden late bridge cannot be rescued by knowing an earlier zero on a different bridge, because after contracting all but the final two bridges those earlier replies are identically zero.

For the relaxed minimax below, the used-query set disappears. The remaining state consists ONLY of the clean and spent candidate masks C,D and depth t. For a query A_z is the mask of tapes with truthful reply z. The next masks are C ∩ A_z and (D ∩ A_z) ∪ (C minus A_z). All impossible replies outside the physical alphabet have the same transition (empty,C). Two clean candidates cannot be distinguished in two reads; a clean and a spent candidate cannot be distinguished in one. These allow safe pruning.

## Exact prefix table

For each fixed shape, allow an arbitrary subset of the eight joining edges to have been read first, all reporting zero, and ignore all nonzero branches before this prefix. Test all continuations of the remaining zero-branch joins and closures, and unrestricted adaptive repeated logical comparisons on every nonzero branch. The count in the table is the least number of pre-read joins making this relaxed continuation possible within 11 total reads.

Rows index a, columns b>=a:
```
0: 6 6 6 5 6 6 8
1:   8 8 8 8 8 6
2:     8 8 8 8 6
3:       8 8 8 5
4:         8 8 6
5:           8 6
6:             6
```

No empty prefix succeeds. The two five-join masks are attachment (0,3), mask 158, and attachment (3,6), mask 94, with the six path edges numbered 0,...,5 in increasing path position and the extra leaves numbered 6,7. Each reads the four central path edges and the leaf at the anchor; neither outer path edge nor the leaf at the path end is read. The masks are reflections up to exchange of leaves. The 28 shapes use just 236,567 distinct unrestricted nonterminal minimax states, because physically used edges need not be retained. The 12-read upper bound remains the [distinct-read delayed-anchor construction](https://github.com/eliottcassidy2000/math/blob/25ff4b16dd71372f2879cdbbab1bda011e19342f/research/gilbreath-binary-shore-one-lie-unanchored-first-path.md).

## Transfer to every larger exceptional endpoint

Immediately after closure k-3, restrict the tapes to be constant on every component obtained by contracting all the n-8 bridges already repaired. There are nine remaining quotient vertices, one of them containing the anchor. All previous closing chords collapse and give identically zero. The previous repaired tree edges give identically zero. Precisely r of the remaining eight tree joins have been read as zeros. The spent/clean masks on the restricted tapes are exactly those obtained on the corresponding eight-bit prefix: the constant replies cannot spend a lie. All subsequent physical comparisons become logical differences or constant queries; repetitions are permitted in our lower bound. Constant queries can be simulated with zero and discarded without helping the original strategy. The remaining original budget is

    n+k - ((n-8)+(k-3)+r) = 11-r.

The last two closures on the restricted zero branch still repair six and two bridges. Apply the two-bridge argument and shape enumeration to that conditional game. At least r=5 necessary, with r=5 forcing the above shape and mask. In particular a naive induction that executes the first large closure before surveying the tail cannot meet the endpoint. It is essential NOT to claim that the 8-bit lower bound outright disproves 22: the early nonzero branches of those r joins can spend the original, larger budget differently.

## Replay
```js
function replay(){
const n=8,K=1<<n,U=(1n<<BigInt(K))-1n,e=[],idx={};const single=x=>!(x&(x-1n));
for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){let a=[0n,0n,0n];for(let x=0;x<K;x++)a[1+(i?((x>>(i-1))&1):0)-((x>>(j-1))&1)]|=1n<<BigInt(x);idx[i+','+j]=e.length;e.push(a)}
const E=(a,b)=>idx[[a,b].sort((a,b)=>a-b).join(',')];let calls=0,cache=new Map();
function ok(C,D,t){if(single(C|D))return true;if(!t||t===1&&C||t===2&&!single(C))return false;const key=(C<<260n)|(D<<4n)|BigInt(t);if(cache.has(key))return cache.get(key);calls++;for(let a of e){let good=true;for(let z of [1,0,2]){let A=a[z],c=C&A,d=(D&A)|(C&(U^A));if((c|d)&&!ok(c,d,t-1)){good=false;break}}if(good&&(!C||ok(0n,C,t-1))){cache.set(key,true);return true}}cache.set(key,false);return false}
const path=[1,2,3,0,4,5,6],pe=path.slice(1).map((v,i)=>E(path[i],v)),ce=E(1,6),de=E(7,8);let rows=[],global=9,pc=x=>x.toString(2).replaceAll('0','').length;
for(let a=0;a<7;a++)for(let b=a;b<7;b++){
 const es=[...pe,E(path[a],7),E(path[b],8)];
 const prefix=mask=>{let C=U,D=0n;for(let i=0;i<8;i++)if(mask>>i&1){let A=e[es[i]][1];D=(D&A)|(C&(U^A));C&=A;}return [C,D]};
 function pass(C,D,i,t){return [0,2,3].every(z=>{let A=e[i][z]??0n,c=C&A,d=(D&A)|(C&(U^A));return !(c|d)||ok(c,d,t)})}
 let [C,D]=prefix(255),A=e[ce][1],c=C&A,d=(D&A)|(C&(U^A));if(!pass(C,D,ce,2)||!pass(c,d,de,1)){rows.push([a,b,-1]);continue}
 let memo=new Map([[255,true]]);function Z(mask){if(memo.has(mask))return memo.get(mask);let [x,y]=prefix(mask),t=10-pc(mask);for(let j=0;j<8;j++)if(!(mask>>j&1)&&Z(mask|1<<j)&&pass(x,y,es[j],t)){memo.set(mask,true);return true}memo.set(mask,false);return false}
 let min=9,counts=Array(9).fill(0),examples=[];
 for(let m=255;m>=0;m--)if(Z(m)){let k=pc(m);counts[k]++;if(k<min){min=k;examples=[m]}else if(k===min) examples.push(m)}
 global=Math.min(global,min);rows.push([a,b,min,counts,examples]);
}return {rows,calls,global};}
const r=replay();if(r.global!==5||r.calls!==236567||JSON.stringify(r.rows.filter(x=>x[2]===5).map(x=>[x[0],x[1],x[4]]))!==JSON.stringify([[0,3,[158]],[3,6,[94]]]))throw Error("prefix");
```

## Fresh archive mechanisms

* [Petersen duad joint seam and p²qr split](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/duad-joint-seam-budget-and-p2qr-marked-split.md): equality of a component count forces selected matching edges and a specific core attachment pattern. Here equality of total budget similarly forces a named contracted shape and the five live positions, not an arbitrary five joins.
* [Mondrian dyadic Ferrers two-mark contact observer](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/mondrian-dyadic-ferrers-one-erasure-adaptive-gap.md): its large-order erasure lower bound identifies the mandatory first physical contact, which cannot be replaced by another question. We instead explicitly relax physical read restrictions, so the prefix obstruction survives even if contraction identifies multiple physical comparisons.
* [Integral tensor leg separation / named Smith seam](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/integral_tensor_leg_separation_marked_smith_seam.md): a fixed Smith profile fails to characterize continuations unless the row submodule is marked in the common middle module. The analogous information here is the named quotient mask of the pre-read joins; merely the count five does not certify the right mask.

The peer [Nemenyi two-bit hand certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797907074104199) further reduces the finite contraction lemma without relying on physical distinctness. This note does not settle actual prime adjacency or the 22-shore endpoint.
