# Row80: exact fixed distinct interval fault law up to the full ceiling

Extend the [24-cut circulant theorem](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md), Cauchy's [sharp 24–40 construction](https://github.com/eliottcassidy2000/math/blob/0a971def47659946eb0739fba9e88fa60fb080f3/research/cauchy-gilbreath-row80-sharp-fixed-interval-noise-packing.md), and the previous [higher-distance bounds](https://github.com/eliottcassidy2000/math/blob/5a3252688c33e3cb2865195983270554bef5f441/research/nemenyi-gilbreath-row80-distinct-interval-high-noise-bounds.md).

For the 262144-gap 47-wheel row80 fixture, with t silently wrong reports and e announced erasures, write D=2t+e+1. The fixed **distinct-interval** minimum is exactly

| D | Minimum reports |
|---|---:|
| 1 | 14 |
| 2–23 | 12D |
| 24–40 | 20D−190 |
| 41–48 | 20D−190+ceil(3(D−40)/2) |
| 49–78 | 23D−322 |
| 79–262144 | 24D−400 |
| >262144 | impossible |

Exact full interval sums cannot beat these lower bounds; reference congruence bits modulo 3 suffice for the upper bounds. This closes the entire finite high-noise gap.

## The named marked groups

Twenty distinct pure bad witnesses each displace exactly one cut. Let S list these cuts:
```js
const S=[31554,99445,100985,104065,104073,104077,126171,141332,149679,149687,157674,161438,161445,189715,202317,224659,225278,235564,235590,256419];
const A=[[152542,152548],[163628,163636],[235563,235568]];
const B=[[225963,225965,225966],[225963,225967,225970,225974]];
```
A contains the three disjoint 2-cut displacement supports of the pure witnesses in groups 3740, 4029, 5732. B contains two different bad displacement supports in group5516, of sizes 3 and 4, intersecting at c=225963. All these supports are disjoint from S. The first B witness has raw edits [225962,225963,225964,225966], the second [225962,225963,225966,225967,225969,225970,225973,225974]. Both live past row80.

On the full 110284-choice ledger, 4147 choices are bad; exactly 590 bad choices leave S unchanged. For each such choice, at least one of the five sets in A∪B is **entirely displaced modulo3**. The sign profiles of the marks are fixed on all choices. In particular S includes both positive and negative possible shifts. With S zero, these five simultaneous-nonzero conditions therefore cover every bad local option, including the order-eight one. The linked groups are independent and have disjoint changed-output frontiers, so the condition applies to globally bad tapes as well.

## Lower bound

The twenty singleton witnesses demand D distinct edges incident to each named vertex in S. Only 190 edges within S can count twice, so at least 20D−190 reports with at least one endpoint in S are necessary.

Each A witness is distinguished by at most 40 of these S-incident edges. Let d=D−40>0. Among edges outside S, each of the three A witnesses requires at least d distinguishing edges. An interval distinguishes at most two of the three A witnesses; between each pair of their disjoint 2-cut supports there are at most four distinct intervals. Thus the union of their distinguishing edges has size at least max(ceil(3d/2),3d−12).

The first B witness has three shifted cuts, so at most 60 S-incident comparisons distinguish it. It needs at least D−60 further edges; at most 18 of these can be among the union of the A-distinguishing edges, since there are just 3·6 distinct comparisons between its support and the six A cuts. It therefore contributes at least max(0,D−78) additional edges. Summing yields exactly the displayed formula for D≥24. Singleton cut degree is at most N=262144, giving the impossibility above that distance. This argument needs only the actual pure witnesses; it is valid even if the observer receives exact sums.

## Upper bound for 41≤D≤N

Start with K20 on S, and connect every S vertex to all twelve distinct outside cuts in A∪B. Add D−31 more arbitrary distinct anchor cuts outside S∪A∪B, each joined to every S vertex. This gives exactly 190+20(D−19)=20D−190 edges. There are N−31 available external positions, so this is possible all the way through D=N. The anchors need not be frozen or read.

If S has nonconstant residues, choose a smallest color class of size s≤10. Its K20 boundary contributes s(20−s), and every external vertex joined to all of S contributes at least s disagreements. Hence at least s(D+1−s)≥D mismatches regardless of external values. S cannot be constant nonzero because its sign types differ. The only remaining case is S identically zero.

Each displaced outside cut (including any chosen new anchor) now pays **20** mismatches on its edges into S. A displaced A pair therefore pays40, the first B support pays60, and the second B support pays80. Further edges boost the insufficient cases.

### D=41..48

Put d=D−40. Between the three physical pairs in A, add a multigraph at group level with degrees at least d and ceil(3d/2) edges: for d even put d/2 edges between each pair of groups; for odd d=2k+1 use k+1,k+1,k. Each group-pair capacity is four distinct physical comparisons; d≤8 makes this feasible. If an A pair is displaced, its new incident edges all disagree when other A cuts are zero. If any outside A cut is displaced and could cancel some new edge, its own twenty S edges pay for all such cancellations (at most two edges from the displaced pair to any one outside cut). B supports already pay ≥D. The sum is exact.

### D=49..59

Add all twelve distinct edges between the different A pairs. Each A pair has eight incident edges of this kind. For each A pair, choose one of its cuts and add D−48 edges to fresh anchors from the existing external bank. This brings its extra incident count to D−40. Each anchor has twenty S edges, so even if it moves, its own mismatch cost covers cancellation of the one added edge from the marked pair. B pays ≥60 already. There are 12+3(D−48)=3D−132 additional edges, achieving the lower bound.

### D≥60

Add all twelve A-to-A cross-group edges and all thirty-six edges joining the six A cuts to the six B cuts. Each A pair then has twenty extra incident edges. From one cut in each A pair, add D−60 distinct comparisons to the existing external anchors, bringing its incident number to exactly D−40. Any moved external cut can cancel at most two incident comparisons from that pair, and its twenty S edges cover them.

The first B support now has eighteen comparisons to A and the second B support has twenty-four. For D>78 connect their common cut c=225963 to D−78 distinct existing external anchors. This ensures at least D−60 extra comparisons from B1, and at least D−80 from B2. For any shifted B support, its comparisons to moved outside cuts are paid by those cuts' twenty S edges (at most four incident comparisons can cancel). Edges from c to anchors have the same property. Thus every bad tape has ≥D mismatches.

The anchor bank has D−31 elements, more than the largest needed number D−60 or D−78. A pair representative and B's common cut are physically different sources, so reusing an anchor across those constructions never repeats an interval. The additional edge count is 48+3(D−60)+max(0,D−78)=3D−132+max(0,D−78), exactly the lower bound.

The range D24..40 uses Cauchy's degree-loaded K20 construction. The marked residual clauses above give an independent verification: charge pairs by weights summing D, charge c by20 and one other mark in each B branch by D−20; make all column degrees at most20 and distribute the remainder of the 20(D−19) outgoing slots to other anchors. For D24..40 the total essential weights are 5D−20 ≤ 20(D−19); round-robin incidence allocation gives each S vertex degree D. The anchor degrees can be chosen at least4 whenever D≥37, and at least2 otherwise. The K20 cut alone settles any class size≥2 when D≤36 and any class size≥3 when 37≤D≤40. In smaller class sizes the outside degrees are at least twice the class size, so the corresponding cut bound is s(D+1−s).

## Reproduce the residual clause certificate

Use the complete local ledger v in the [row80 interval proof](https://github.com/eliottcassidy2000/math/blob/3a0074b5208ef106277df3ff91ca1dc3de946cb6/research/shannon-gilbreath-wheel47-row80-sharp-fourteen-interval-bits.md). Set S,A,B as above and run:
```js
let n=0,all=0,profiles=new Map(),marks=new Set([...S,...A.flat(),...B.flat()]);
for(const [g,l,E] of v.late){
 let H=0,k=0,C=new Set();
 for(let i=E[0];i<=E.at(-1);i++){
  if(E[k]===i){H+=v.d[i]/2;k++}
  if(H){if(marks.has(i+1)){if(!profiles.has(i+1))profiles.set(i+1,new Set());profiles.get(i+1).add(H)}
        if(H%3)C.add(i+1)}
 }
 if(l>80){all++;if(!S.some(x=>C.has(x))){n++;
   if(![...A,...B].some(L=>L.every(t=>C.has(t))))throw Error("residual");
 }}
}
if(all!==4147||n!==590||[...profiles.values()].some(x=>x.size!==1))throw Error("ledger");
```
The upper uses graph-degree incidence, not an assumption that additional anchors are neutral. This is an exact finite robustness result for actual-reference row80 certification, not an infinite Gilbreath theorem.
