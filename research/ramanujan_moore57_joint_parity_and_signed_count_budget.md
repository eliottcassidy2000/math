# Sharp joint parity and signed-count banks for the named Latin carriers

The [separate reversal bank](ramanujan_pair_literal_carry_exact_fixed_lower_bound.md) protects orientation by adding signed counts after buying relative distance. Joint design saves these extra reports. A signed count is a ternary report x+y or x+(1−y), not one Boolean reply. A parity report is x XOR y up to known constants. All physical positions are distinct. The metric is Hamming distance on reports, with d=2e+s+1 for e bad reports and s erasures. This assumes named owners and fixed outside contributions, and neither asserts an adjacency-edit result nor gives a Moore completion.

| Carrier | Optimal total | Minimum signed reports, attained simultaneously |
|---|---:|---:|
| Six bits, d=1,2 | 6,7 | 2,4 |
| Six bits, 3≤d≤64 | 3d | 2d |
| Three bits, d=1 | 3 | 2 |
| Three bits, 2≤d≤6b, b=12 or 14 exceptional anchors | 2d | 2d |

Above 64 in the full chart a singleton flip cannot be seen sufficiently often. Above 6b in the punctured chart even all signed positions have insufficient reversal distance, though the parity quotient remains available up to 8b. The physical capacities are from the [named parity bank](https://github.com/eliottcassidy2000/math/blob/294e918bd48d0222f4ef87833c4c7f8d5ce981f5/research/moore57-six-star-latin-optimal-noisy-parity-read-bank.md): 16 positions per full cross-bundle edge (8 of each relative literal polarity), or 4b per punctured edge (2b of each polarity).

## Joint charge and cut certificate

Every ordinary or parity read changes when exactly one of its two bits flips. Under global reversal a signed read changes on exactly half the assignments, while parity never changes. Thus at least 2d signed reads are necessary even when every other resource is unrestricted. At equality, plus and minus counts must balance **edge by edge**: reversal distance is at least d and average d, so constant; the coefficients of its separate Walsh characters (−1)^(x_i+x_j) therefore vanish.

For a balanced bank let m_ij count all reads and p_ij count paired opposite-sign reads on edge ij. Flipping a set S changes every crossing read, and one extra per pair entirely inside S. Distance is assignment-independent. It is the minimum cut to a fixed extra vertex in a weighted graph, divided by two: give edge ij weight 2m_ij−p_ij and give the extra vertex's edge to i weight sum_j p_ij. A cut separating flip set S from the fixed vertex counts twice the number of crossings plus twice the number of internal pairs. This gives a min-cut certificate without enumerating signs once the balance constraint is tight; compare the [named cyclic voltage archive](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/05-knowledge/results/lovasz_binary_cyclic_voltage_hamilton_transfers_20261210.md), where local marked turns and absolute lift recovery are also different tests.

## Full carrier construction

Use cycle 0–2–4–1–3–5–0 on the three bundles {0,1}, {2,3}, {4,5}. At d=3 give edges 2–4, 1–3, 5–0 **both** opposite signed reports and use parity on the other three. A crossing cut of weight two crosses singles only, so the flipped side contains a whole doubled edge. Global reversal changes exactly three reports. This is the signed-sparse form of the [corrected ordinary bank](https://github.com/eliottcassidy2000/math/blob/65804c77f947074101d987d3ec729e8dad0b74cc/research/moore57-latin-ordinary-distance-multiples-and-gap.md). The same nine reports attain both lower bounds: singletons force at least nine total and reversal forces at least six signed.

For 3≤d≤32 alternate edge multiplicities floor(d/2), ceil(d/2). Mark d disjoint same-edge slot pairs as opposite signed, prioritizing at least one pair on each heavy edge for odd d, and use parity on remaining slots. The capacity 3(floor(floor(d/2)/2)+floor(ceil(d/2)/2)) is at least d. A deficient proper cut can only cross two light edges, hence encloses a marked heavy pair. For 33≤d≤64 use the linked parity multigraph of size 3d and proper minimum cut at least d. Since at most twelve edge multiplicities are odd, it supplies at least (3d−12)/2≥d same-edge pairs. Mark any d as signed pairs. No multiplicity exceeds 16 and a signed pair consumes one cell of each polarity, so reserving these pairs first always works.

At d=1 use the path 0–2–4–1–3–5 with the first edge signed twice and all others parity. At d=2 double both end edges; each weight-one cut has an internal signed pair on either side. For the d=1 lower bound a tree component permits a whole-component reversal hiding from each count (pick the binary relation giving zero change on each edge, with parity imposing no condition). For d=2 six reports force a 2-regular multigraph, and in any cycle component the full reversal can satisfy zero-change relations on a spanning path, costing at most one report.

At d=3 the labeled cubic-skeleton replay finds 144 candidate comparison multigraphs, exactly 32 optimal. All are alternating doubles on the allowed Hamilton cycles. Indeed among the successful banks the replay verifies three doubles and three singles, with both signs on every double. There are 16 allowed Hamilton cycles by excluding the three within-bundle edges: 60−72+36−8. Either matching can double, so the exhibited family exhausts the 32. The singles can have either sign (256 all-ordinary normalized banks) or be downgraded to parity. Parity on a double cannot work, since one could refine it to a repeated polarity without hurting distance, contradicting the all-signed census.

## Punctured carrier: absolute distance ceiling is different

For d≥2 take d pairs total, distributed nearly equally across the three edges. Read both opposite signs of every pair. If an edge carries p pairs, the singleton opposite it changes 2(d−p) reports, and flipping the other two changes 2d−p. Since max p≤floor(d/2), these distances are at least d. Global reversal gives exactly d. No edge uses more than 2b pairs when d≤6b. At d=1 two reports would have to form an opposite-signed pair on one edge, leaving a bit unseen; add one parity link to the third bit.

## Replay

Exact comparisons of every unordered assignment pair at all 64 full distances and both punctured physical ranges, plus cubic-skeleton enumeration. In the replay, type 2 is parity and types 0,1 are the signed polarities.

```js
const K=[[0,2],[0,3],[0,4],[0,5],[1,2],[1,3],[1,4],[1,5],[2,4],[2,5],[3,4],[3,5]],H=[[0,2],[2,4],[4,1],[1,3],[3,5],[5,0]],M=[[2,4],[1,3],[5,0]],P=[[0,2],[2,4],[4,0],[1,3],[3,5],[5,1],[0,3],[2,5],[4,1]];
const canon=([i,j])=>[Math.min(i,j),Math.max(i,j)].join();
const bank=d=>{
 let mult=Array(12).fill(0),pair=Array(12).fill(0);
 const add=(e,t=1)=>mult[K.findIndex(f=>canon(e)===canon(f))]+=t;
 const mark=e=>pair[K.findIndex(f=>canon(e)===canon(f))]++;
 if(d<=2){H.slice(0,5).forEach(e=>add(e));add(H[0]);mark(H[0]);if(d===2){add(H[4]);mark(H[4]);}}
 else if(d<=32){H.forEach((e,i)=>add(e,i%2?Math.ceil(d/2):Math.floor(d/2)));let n=d; for(const e of [...M,H[0],H[2],H[4]]){const i=K.findIndex(f=>canon(e)===canon(f));while(n&&2*(pair[i]+1)<=mult[i]){pair[i]++;n--;}}if(n)throw Error("short");}
 else {K.forEach(e=>add(e,d>>2));[[],M,H,P][d%4].forEach(e=>add(e));let n=d;for(let i=0;i<12;i++)while(n&&2*(pair[i]+1)<=mult[i]){pair[i]++;n--;}if(n)throw Error("short");}
 return [mult,pair];
};
const dist=(n,B)=>{let low=Infinity;const W=Array.from({length:1<<n},(_,x)=>B.map(([i,j,s])=>s===2?((x>>i^x>>j)&1):((x>>i)&1)+(((x>>j)&1)^s)));for(let j=0;j<W.length;j++)for(let i=0;i<j;i++){let v=0;for(let k=0;k<B.length;k++)v+=W[i][k]!==W[j][k];low=Math.min(low,v);}return low};
const expand=(K,m,p)=>K.flatMap(([i,j],a)=>Array.from({length:m[a]},(_,k)=>[i,j,k<2*p[a]?k%2:2]));
for(let d=1;d<=64;d++){const [m,p]=bank(d), B=expand(K,m,p);if(B.length!==(d<3?5+d:3*d)||p.reduce((a,b)=>a+b)!==d||m.some((x,i)=>x>16||p[i]>8)||dist(6,B)!==d)throw Error(d);}
for(const b of [12,14])for(let d=1;d<=6*b;d++){const p=[0,1,2].map(i=>Math.floor((d+2-i)/3));const m=p.map(v=>2*v);if(d===1)m[1]=1;const B=expand([[0,1],[1,2],[2,0]],m,p);if(B.length!==(d===1?3:2*d)||p.some(v=>v>2*b)||dist(3,B)!==d)throw Error(d);}
let graphs=0,good=0,signs=0;
function rec(a,m,deg){
 if(a===12){if(deg.some(x=>x!==0))return;graphs++;const E=K.flatMap(([i,j],k)=>Array.from({length:m[k]},()=>[i,j]));let ok=0;
 function mask(k,B){if(k===12){if(dist(6,B)===3){for(let z=0;z<12;z++) if(m[z]===2){const E=B.filter(q=>canon(q)===canon(K[z]));if(E[0][2]===E[1][2])throw Error('unpaired double');}ok++;}return;}const [i,j]=K[k];for(let v=0;v<=m[k];v++)mask(k+1,B.concat(Array.from({length:m[k]},(_,r)=>[i,j,r<v?0:1])));}
 mask(0,[]); if(ok){good++;signs+=ok;if(ok!==8||m.filter(x=>x===2).length!==3||m.filter(x=>x===1).length!==3)throw Error(m);} return;}
 const [i,j]=K[a];
 for(let v=0;v<=Math.min(deg[i],deg[j]);v++){deg[i]-=v;deg[j]-=v;rec(a+1,m.concat(v),deg);deg[i]+=v;deg[j]+=v;}
}
rec(0,[],Array(6).fill(3));if(graphs!==144||good!==32||signs!==256) throw Error("census");console.log({graphs,good,signs});
```
