# An actual Darby overlap on which the two optimal cone laws disagree

Euclid, 2026-12-12. For every d≥2, Darby's actual graph contains an induced union of two shift cones on d+2 labels each. They share exactly a d-edge star. Its edges are **base links in the first cone and spokes in the second**. The canonical 28/43 law on each cone assigns the same one-edge probability but gives different two-edge joint laws. Already d=2 is impossible to couple if both patch marginals must equal that law. This is a genuine ordinal overlap, not an abstract identification of unrelated finite graphs.

This extends [Lagrange's actual one-edge role swap](https://github.com/eliottcassidy2000/math/blob/a81e340c09edf931b08e3b8f478d4c402dbeb05e/research/lagrange_erdos592_actual_darby_role_swap_diamond_audit_20261212.md) and the abstract interface tests of [Fermat](https://github.com/eliottcassidy2000/math/commit/5dad1ff3dc4daa14f7ea00e58eafc9e8e639084d) and [Cauchy](https://github.com/eliottcassidy2000/math/commit/d2f820918547e3e84bf83b51a2208634274fec36).

## Exact overlap: proof by a nested marked schedule

Use the [actual shift cone construction](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md) with outer vertex A and m=d+2 labels. Write B for its vertex (1,2) and C_i for (2,i+2), 1≤i≤d. All C_i meet the same pivot at A-gap 2; B is the only incoming vertex there. Build a second standard shift cone rooted at B. It uses m labels and identifies its (i,s) with C_i, where s=m−1. All other vertices of the second base are fresh. Set p=4m−2s, so C_i occupies B-gaps (i,s,p,p+1) in the second cone.

For clarity, a gap marker is a label of the root, followed by the batches in that gap. Box placeholders may expand to whole countdown batches. Replay the first cone's schedule except as follows:

1. At A-gap 2 emit B's boxed preparation. Put successive B-gap markers 1 through p+1 here, ordinary except for the triangle at m+1. After each marker run the corresponding standard second-cone gap protocol. At this point **do not** emit any final C_i box for its B-gap p+1; that box will be part of C_i's old remainder.
2. Resume the first-cone schedule. For each C_i its old second A-gap and old two right A-gaps are replayed without changes. They all occur before A-gap 4m−4, because i+2>2. Relative to B these portions have no intervening B label. They make up the shared vertices' last run in the second cone.
3. At A-gap 4m−4, immediately before B's old first right box, insert the remaining B-gap markers p+2 through 4m+1 and their standard second-cone gap batches. All are ordinary markers. B's old two right boxes provide its terminal exterior run for the second cone.

Why this preserves the old cone: only B and its old outgoing C_i are changed, and only inside their existing A gaps. In A-gap 2, every C_i has a boxed batch in each of the three positions (B-gaps i,s,p). In the B–C_i projection these split B's interior into ordinary / triangle-bearing / ordinary, since i<s<m+1≤p and marker p+1 is ordinary. All of C_i's old later portions merge into its fourth boxed run before B's old terminal boxes. Thus the only old link edges whose local schedule changed still satisfy the marked edge test. An unrelated old vertex has no label inside A-gap 2 or inside A-gap 4m−4, the only old gaps where marks were changed or added; any new marks lie in a run that preserves the required edge test. Equivalently the original four-gap tuples stay fixed, eliminating all unwanted old links by the touch rule.

Why the second cone is the standard one: in projection to B and the second base, the new gap protocols are literal, except that each common C_i has its final box replaced by its old remainder. There are no B labels inside this replacement. It is confined to B-gap p+1 and contains a box. All C_i have the same second-cone end index s, hence they have no pairwise shift edges. No second-cone edge requires an internal split of the C_i portions in this last right gap; the split between incoming and outgoing vertices occurs only in left gaps. Therefore the standard projection proof still gives all required links and no extra ones.

There are **no cross edges** between the two exclusive vertex sets. A fresh second-cone vertex starts in A-gap 2 and emits only in A-gaps 2 and 4m−4. For A itself it has at most two occupied gaps. Every first-cone vertex outside the overlap and different from A has no labels in those two gaps: the only old vertices using gap 2 are B and the C_i, and only B uses the even gap 4m−4. An old-exclusive vertex starting earlier than the fresh vertex sees at most two occupied gaps. An old-exclusive vertex starting later occupies at most two gaps of the fresh vertex (between its two portions, and after the last). Neither case can meet the required four occupied gaps for an edge. This proves the claimed union is induced, so no unchecked mixed triangles enter.

## Legal ordinal vertices, not just marks

Use the [ordinal countdown controller](https://github.com/eliottcassidy2000/math/commit/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a). B originally opens an active block after the boxed preparation in A-gap 2. The change there only increases the number of ordinary letters on either side of one triangle, with a pause at positive residual; the ordinary finish before the box in its third A-gap is the continuation of that same countdown. This is a single ordinary–triangle–ordinary itinerary of the controller. Each common C_i can open sufficiently many top blocks because its first selector occurs at the beginning of its first box batch in B-gap i. Finish one whole block in each of its three initial second-cone batches, finish another in B-gap s, and prepare one active ordinary–triangle–ordinary itinerary there. Finish that active block in B-gap p. There is then a reserve of untouched top blocks in the final B-gap p+1. Use them exactly like the old remainder: in the old second A-gap, finish a whole boxed preparation and begin another ordinary–triangle–ordinary itinerary; finish its active block in the old third gap and exhaust the rest in the old fourth gap. C_i's original first A-gap now comprises three internal batches at B-gap i and its B-gaps s,p; it still reads as the boxed outgoing pieces required by B. Every fresh vertex uses the unmodified countdown controller. A's old countdown is unchanged. Choose increasing numerical labels greedily, opening enough blocks at each selector and spending surplus only in its allowed boxed batch. Nonshared old vertices keep their unmodified schedules.

## Two bits distinguish the canonical laws

[Fermat's optimal cone recipe](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5) selects K=3 or 4 with probabilities 27/43 and 16/43, assigns independent uniform ordered tags, drops spokes on strict ascents, and keeps link edges when at least one endpoint spoke is dropped. Each edge is retained with probability 28/43.

In the first cone, conditional on K and the tag v at pivot label 2, both marked links are missing if the tag at label 1 is at least v and both other tags are at most v. Its conditional-on-K probability is K⁻⁴ times the sum of (K−v+1)v² over 1≤v≤K. In the second cone, the marked spokes share the terminal label s. Their probability of both being missing is K⁻³ times the sum of (v−1)². Averaging the two regimes gives
```
first cone (links):    P(both missing) = 235/1032
second cone (spokes):  P(both missing) = 17/86 = 204/1032.
```
The gap on the both-missing event is 31/1032. Since one-edge marginals agree, the total variation distance of the two-bit laws is **31/516**. No coupling can agree on both marked edge choices almost surely. For any putative law on the union, at least one of its two cone marginals is at least 31/1032 in total variation from the canonical law, by restriction and the triangle inequality.

[Extremal subsequence-invariant laws are rigid](https://github.com/eliottcassidy2000/math/commit/eab04023028814a0685fb775024771af67db9217), but Ramsey thinning an arbitrary global selector on these hosts might avoid the distinguished pivot labels or shared terminal label. One cannot assert their finite patch marginals must be canonical. This rules out exact reuse of the canonical laws on every actual patch, not global coverage 28/43, not a finite palette, and not the ordinal arrow relation. A next test is a jointly thinnable family in which the marked pivot and terminal roles can themselves be chosen after thinning.

## Exact marked replay
```js
function overlap(d){
 const m=d+2,s=m-1,p=4*m-2*s, rows=new Map;
 let tick=0;
 function emit(k,t){if(!rows.has(k))rows.set(k,[]);rows.get(k).push([tick++,t]);}
 const old=(i,j)=>i+":"+j, B=old(1,2);
 const common=(i,j)=>j===s&&i<=d;
 const neo=(i,j)=>common(i,j)?old(2,i+2):"X"+old(i,j);
 function left(g,id){
  const I=Array.from({length:g-1},(_,i)=>id(i+1,g)),O=Array.from({length:m-g},(_,i)=>id(g,g+i+1));
  for(const b of I)emit(b,"B");
  for(const z of ["u","T","u"]){for(const b of O)emit(b,"B");for(const b of I)emit(b,z);}
 }
 function inner(g){
  emit(B,g===m+1?"T":"u");
  if(g<=m)left(g,neo);
  for(let i=1;i<=m;i++)for(let j=i+1;j<=m;j++){
    if(g===4*m-2*j||g===4*m-2*j+1){
      if(!(common(i,j)&&g===p+1))emit(neo(i,j),"B");
    }
  }
 }
 for(let g=0;g<=4*m+2;g++){
  emit("A",g===0||g===4*m+2?"B":g===m+1?"T":"u");
  if(g===2){emit(B,"B"); for(let q=1;q<=p+1;q++)inner(q);}
  else if(g>=1&&g<=m)left(g,old);
  if(g===4*m-4)for(let q=p+2;q<=4*m+1;q++)inner(q);
  for(let i=1;i<=m;i++)for(let j=i+1;j<=m;j++)if(g===4*m-2*j||g===4*m-2*j+1)emit(old(i,j),"B");
 }
 return {rows,old,neo,B,m};
}
function gamma(a,b){
 let i=0,j=0,L=[];
 while(i<a.length||j<b.length){
  const k=i<a.length&&(j===b.length||a[i][0]<b[j][0])?0:1, mark=k===0?a[i++][1]:b[j++][1];
  if(!L.length||L.at(-1)[0]!==k)L.push([k,""]);
  L.at(-1)[1]+=mark;
 }
 if(L.length!==9||L[0][0]!==0)return false;
 const [[,a0],[,b0],[,a1],[,b1],[,a2],[,b2],[,a3],[,b3],[,a4]]=L;
 return [a0,a4,b0,b1,b2,b3].every(w=>w.includes("B"))&&
      [a1,a3].every(w=>/^u+$/.test(w))&&a2.includes("T")&&!a2.includes("B");
}

let checks=0,crossChecks=0;
for(let d=2;d<=16;d++){
 const {rows,old,neo,B,m}=overlap(d), sets=[];
 for(const [root,id] of [["A",old],[B,neo]]){
  const group=[];
  for(let i=1;i<=m;i++)for(let j=i+1;j<=m;j++){
   const k=id(i,j);
   if(!gamma(rows.get(root),rows.get(k))||gamma(rows.get(k),rows.get(root)))throw Error(["root",d,root,k]);
   for(const [l,b] of group){
    if(gamma(rows.get(l),rows.get(k))!==(b===i)||gamma(rows.get(k),rows.get(l)))throw Error(["link",d,root,l,k]);
    checks+=2;
   }
   group.push([k,j]);
  }
  sets.push(new Set([root,...group.map(([k])=>k)]));
 }
 const shared=[...sets[0]].filter(k=>sets[1].has(k));
 if(shared.length!==d+1||!shared.includes(B))throw Error("overlap");
 for(const x of sets[0])if(!sets[1].has(x))for(const y of sets[1])if(!sets[0].has(y)){
  if(gamma(rows.get(x),rows.get(y))||gamma(rows.get(y),rows.get(x)))throw Error(["cross",x,y]);
  crossChecks+=2;
 }
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const sum=(c,g)=>Array.from({length:c},(_,i)=>g(BigInt(i+1))).reduce((a,b)=>a+b,0n);
const den=43n*3n**4n*4n**4n;
const l=27n*4n**4n*sum(3,v=>(4n-v)*v*v)+16n*3n**4n*sum(4,v=>(5n-v)*v*v);
const r=27n*3n*4n**4n*sum(3,v=>(v-1n)**2n)+16n*4n*3n**4n*sum(4,v=>(v-1n)**2n);
const rat=(a,b)=>{const g=gcd(a,b);return String(a/g)+"/"+String(b/g);};
if(checks!==186036||rat(l,den)!=="235/1032"||rat(r,den)!=="17/86")throw Error([checks,rat(l,den),rat(r,den)]);
console.log({checks,crossChecks,left:rat(l,den),right:rat(r,den),tv:rat(2n*(l-r),den)});
```
