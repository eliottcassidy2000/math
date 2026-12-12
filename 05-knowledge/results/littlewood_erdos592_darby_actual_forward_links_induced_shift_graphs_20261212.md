# Actual Darby forward links contain arbitrarily large induced shift graphs

2026-12-12. This answers the lifting question left in [Euclid's two-shift forward-link projection](https://github.com/eliottcassidy2000/math/blob/c40356573cfd7a5a58d843e6a64e5dc55958972e/05-knowledge/results/euclid_erdos592_darby_forward_link_two_shift_projection_20261212.md). For every s≥2, a single vertex A in [Darby's actual Γ₁ on G_(ω³)](https://doi.org/10.1006/jctb.1999.1903) has an induced shift graph on the ordered pairs (i,j), 1≤i<j≤s, in its forward neighborhood. Thus the finite forward links have **unbounded chromatic number**. This closes the uniform forward-link coloring shortcut for Darby, not the finite edge-split question, the Schipperus route, or [Erdős #592](https://www.erdosproblems.com/592).

## Choose the gaps of one actual outer vertex

Prepare A as in the [legal ordinal countdown controller](https://github.com/eliottcassidy2000/math/blob/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a/research/erdos592-darby-interior-palette-ordinal-lift.md). Complete one whole ω² block in its left exterior. Inside an active second ω² block, use two successive ω countdowns. Pick s gaps L_1<⋯<L_s in the ordinary part of the first countdown, before its closing triangle mark, and 2s gaps in the ordinary part of the second:
```
R_s^- < R_s^+ < R_(s−1)^- < R_(s−1)^+ < ... < R_1^- < R_1^+.
```
Complete A's active block and any remaining blocks in its right exterior after the selected gaps. There are no A boxes between any selected left and right gaps, and at least one A triangle mark between the two lanes. All A labels separating gaps within a single lane are unmarked. The countdowns can be made as long as needed; excess steps before or after the selected gaps need not carry any other vertex.

Assign the vertex X_(i,j) its four A-relative gaps
```
L_i, L_j, R_j^-, R_j^+.
```
All four runs will have a box. Hence each X_(i,j) is an actual forward neighbor of A.

## A simultaneous legal program at each left gap

At L_j, distinguish vertices **ending** their index-pair there, X_(i,j) with i<j, and vertices **starting** there, X_(j,k) with j<k. Each ending vertex is in its second run relative to A, and each starting vertex in its first. In that gap, use the following order, iterating through each finite group whenever it is named:
```
all ending vertices: a complete spare block, then prepare their active block
all starting vertices: first complete block batch (including each top selector)
all ending vertices: one ordinary label
all starting vertices: second complete block batch
all ending vertices: one triangle label
all starting vertices: third complete block batch
all ending vertices: one ordinary label, then pause
all starting vertices: fourth complete block batch.
```
Each starting batch completes one whole ω² block, hence has a box. Take its top selector at least seven, allowing four blocks in the first run, a spare and an active block in the second, and at least one more in the fourth. The ending active block realizes the three prescribed letters by the known controller with N=R=1. A pause leaves it valid until its third A-relative run. In R_j^- complete that active block for all X_(i,j), and in R_j^+ complete their remaining blocks. Both runs contain a box.

Every local program is finite: choose all labels for its vertices increasing after the preceding A label, then choose A's next label larger than all labels just used. At A's finite countdown steps its residual transition is independent of the size of that next label. The two A countdown selectors need only be chosen when entering their respective blocks; at each they can exceed both the preceding labels and the required number of slots. This supplies actual G_(ω³) coordinates, not a fixed-gap assumption or an abstract marked host.

## Containing the intended edges, excluding all others

For B=X_(i,j) and C=X_(j,k) with i<j<k, the four batches of C in L_j separate the three prescribed interior letters of B. In their pair projection B's second-run preparation merges into its initial exterior run, and B's eventual closure and final blocks into its final exterior run. The rest of C appears after its fourth batch but before B's closure, since L_k and both R_k gaps precede R_j^-. Thus the pair's nine runs are valid and B→C.

Conversely, order two distinct vertices by their first labels. If B=X_(i,j) is the outer one and C=X_(k,l) is a joined inner one, the forward-link projection says the first C gap touches the second B gap, or its fourth touches the third B gap. The right touch is impossible because all plus gaps are distinct from all minus gaps. The left touch says L_k=L_j, or k=j. This excludes every unintended adjacency (including when the first indices agree). The lift is therefore induced. The shift graph has chromatic number ceil(log₂ s), proving unboundedness.

## Replay of the marked schedule

The code abstracts entire legal exterior batches as single box tokens; the countdown construction above supplies their actual lift. It checks each A–X edge and 25,704 X–X pairs through s=16.

```js
function test(s){
 const v=[];for(let i=1;i<=s;i++)for(let j=i+1;j<=s;j++)v.push({i,j,k:v.length+1});
 const w=[[0,"b"]],put=(x,t)=>w.push([x.k,t]), a=t=>w.push([0,t]);
 for(let l=1;l<=s;l++){
   a("u");
   const close=v.filter(x=>x.j===l),open=v.filter(x=>x.i===l);
   close.forEach(x=>put(x,"b"));
   for(const t of ["u","t","u"]){open.forEach(x=>put(x,"b"));close.forEach(x=>put(x,t));}
   open.forEach(x=>put(x,"b"));
 }
 a("t");
 for(let j=s;j>=1;j--){a("u");v.filter(x=>x.j===j).forEach(x=>put(x,"b"));a("u");v.filter(x=>x.j===j).forEach(x=>put(x,"b"));}
 a("b");
 function edge(a,b){
   let r=[];
   for(const [k,t] of w)if(k===a||k===b){if(r.at(-1)?.[0]!==k)r.push([k,""]);r.at(-1)[1]+=t;}
   if(r.length!==9||r[0][0]!==a||r.at(-1)[0]!==a)return false;
   return [0,1,3,5,7,8].every(i=>r[i][1].includes("b"))&&[2,6].every(i=>/^u+$/.test(r[i][1]))&&!r[4][1].includes("b")&&r[4][1].includes("t");
 }
 let pairs=0;
 for(const x of v){
  if(!edge(0,x.k))throw Error("missing forward neighbor");
  for(const y of v)if(x.k<y.k){if(edge(x.k,y.k)!==(x.j===y.i))throw Error([x,y]);pairs++;}
 }
 return pairs;
}
let n=0;for(let s=2;s<=16;s++)n+=test(s);
console.log({pairChecks:n});
```
