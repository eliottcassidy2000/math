# Frankl at 161: a second projection witness and the three-tight edge-base census

**Status.** Proved transfer and finite-exact local census. Conditional application to a normalized minimum counterexample, using the directional lemmas below. This does **not** exclude size 161 or improve the universal size bound.

The [proposed 161-set theorem](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/research/finite161/README.md) gives \(B(c)\le 2c\) for \(c\le79\), where \(B(c)\) bounds the size of a finite union-closed family with nonempty union and maximum point degree at most \(c\). The inherited [cap table](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/research/finite159/README.md#consequences-for-degree-caps) still gives \(B(80)\le162\), not \(160\). In the 161-row candidate the scalar excess inequality at \(c\le79\) stalls when three columns have degree 80: \(3(80-c)\ge161-2c\). The feedback below retains the identities and edge-base incidences of two projected degree witnesses.

## 1. Second witness from a smaller cap

Write \(m=2t+1\) and \(d_v\le t\). Delete coordinate \(x\) by projection. Put
\[
P_x=\{A:x\notin A,\ A,A\cup\{x\}\in\mathcal F\},\qquad
r=|P_x|,\quad j_v=|\{A\in P_x:v\in A\}|,\quad
\ell_v=t-d_v+j_v.
\]
The projection has size \(2t+1-r\) and the surviving degrees are \(t-\ell_v\). Write \(d=\min_{v\ne x}\ell_v\). Suppose \(r\ge2d+1\), \(t-r+d\ge1\), and \(B(t-r+d)\le 2(t-r+d)\). **Two distinct surviving columns satisfy**
\[
\ell_v\le r-d-1. \tag{1}
\]
Here the first can be the minimizer. Otherwise every other column has \(\ell\ge r-d\). Delete \(k=r-2d\ge1\) rows containing the minimizer, each time choosing an inclusion-minimal such row. Each deletion preserves union closure because one proper union summand would have to contain that point. There are enough such rows since \(t-d-k=t-r+d\ge1\); the surviving union is nonempty. The new maximum degree is at most \(t-r+d\) and the new size is \(2(t-r+d)+1\), a contradiction. In particular for \(r=2d+1\) two columns attain the minimum. For larger \(r\), (1) is stronger than just imposing the bound on the best column.

For model integration: if the minimum is represented by a finite selector for \(d\), require at least two marked indices with \(\ell_v\le r-d-1\) in the same projection block. Do not apply a “has two maxima” test to general odd projected sizes.

## 2. Local compression retaining a common stabilizer

The inputs from [Long's saturation note and appendix](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/research/feedback/saturation151/research_note.md#appendix-full-directional-edge-proofs) are used at general \(t\), in its stable, separated minimum convention: \(r\ge2d+1\); every minimizer has \(j_v\ge2\); at least \(r-d-1\) edges are wholly residual. With exactly three tight columns (full degree \(t\)), no basis member contains two of them. A basis member is a nonempty member not a union of two proper members. Tight columns are maximal by separation.

Fix the three tight columns \(x,y,z\) and \(a=j_y>0\). Put \(Q=\{B\in P_x:y\in B\}\). Every basis member \(G\) containing \(y\) omits \(x,z\), so adjoining \(G\) takes all of \(P_x\) into \(Q\). Indeed, adjoining any row omitting \(x\) preserves the two lifts of every edge base. These \(y\)-basis members have intersection \(\{y\}\): a common extra coordinate would contain the entire column of \(y\), contrary to maximality and separation. Thus every \(y\)-absent \(B\in P_x\) is an intersection of elements of \(Q\) with \(y\) erased. This gives the inherited bound \(r\le a+2^{a-1}\). It also ensures that a coordinate constant on \(Q\), other than \(y\), is constant on all of \(P_x\).

For the new, stronger census, erase \(y\) **and** the constant coordinates on \(Q\). For each remaining coordinate, its absence set on \(Q\) is a nonempty proper principal ideal in the join-semilattice \(Q\): absence is downward closed and closed under joins, so take the union of all rows omitting that coordinate. Its principal ideal determines its membership pattern. Hence there are at most \(a-1\) nonconstant types. Identify coordinates of each type. This is injective on \(Q\) and on the \(y\)-absent lower layer separately, because both are unions of whole types after discarding constant coordinates. Crucially this quotient also supports the following stabilizer test.

Write \(L\) for the resulting lower layer and keep \(Q\) for the upper layer in their common bit space. Both layers are union-closed; \(L\vee Q\subseteq Q\). A generator is represented by the mask of all types it contains in full. For each true generator containing \(y\), that mask \(g\) satisfies
\[
q\vee g\in Q\ (q\in Q),\qquad b\vee g\in Q\ (b\in L).
\]
In fact if an input lacks a type, any output of adjoining the generator must contain either that whole type or none; partial membership cannot fake a mask. The intersection of all true generator masks is zero. If \(z\) is nonconstant with type \(j\), all these masks avoid \(j\). Therefore the intersection of **all admissible masks avoiding \(j\)** must be zero and the collection must be nonempty. This test is necessary, not a claim that the local model lifts to a full family. Without the common stabilizer filter, a nine-row mask profile \(Q=(6,5,3,7)\), \(L=(0,1,2,3,7)\) has another degree-four column; all admissible masks contain at least two bits, so none avoiding its type can have intersection zero. One-coordinate marginal entropy does not detect this obstruction.

| \(a=j_y\) | \(r\) | Enumerated two-layer mask profiles before testing \(z\) | Allowed nonconstant \(j_z\) after test |
|---:|---:|---:|:---|
| 3 | 7 | 1 | none |
| 4 | 9 | 49 | 2, 7 |
| 4 | 10 | 18 | none |
| 4 | 11 | 4 | none |
| 4 | 12 | 1 | none |
| 5 | 11 | 4973 | 1, 2, 4, 7, 9, 10 |
| 5 | 12 | 3403 | 1, 2, 10, 11 |

These are labeled profiles with possible unused padded types, not a count of isomorphism classes. A third distinct tight \(z\) has \(j_z>0\): otherwise every \(z\)-row contains \(x\), since any \(x\)-absent \(z\)-row can be adjoined to any edge base. This would make the columns of \(x,z\) identical at equal full degrees. Thus a constant \(z\) contributes \(j_z=r\).

## 3. Return to the 161-row constraints

Assume a stable separated minimum with exactly three degree-80 columns. The stated \(B(c)\) input suffices for the following constraints on each tight direction \(x\).

* **Seven edges require two distinct degree-79 exterior witnesses**, each with \(j=2\), and each sharing a basis member with \(x\). Indeed \(d=3\) and (1) requires two minima. If a tight \(y\) had \(j_y=3\), equality in the intersection bound gives upper rows \(A,C,A\cup C\) and lower rows their intersection closure with \(y\) erased. Every other coordinate has \(j\) in \(\{0,4,7\}\); no second minimum could have \(j=2\) or \(3\). Thus both minima have deficit one and \(j=2\). Degree-79 columns are maximal in the stable order by the inherited leaf gap. If a witness shared no basis member with \(x\), the inherited intersection bound would give \(r\le2+2=4\). The original at-least-one near-tight witness test did not distinguish the seven-edge case.
* **Nine edges with no degree-79 column require a degree-78 witness with \(j=2\)**. For \(r=9\), tight columns have \(j\ge4\) by the inherited bound, and any nontight minimizer has deficit at least two and \(j\ge2\). Thus \(d=4\) and (1) requires two minima. They cannot both be tight with \(j=4\), by the nine-row census. A nontight minimizer must have deficit two because \(j\ge2\).
* **If all nontight degrees are at most 72, each tight direction has at least 13 complete edges and six residual edges** (the inherited corresponding floor was nine and four). For a contradiction suppose \(r\le12\). The inherited nine-edge floor applies, and \(r\le a+2^{a-1}\) rules out a tight minimizer with \(a\le3\). A nontight column cannot minimize, so \(d=a\in\{4,5\}\). The second-witness threshold in (1) is at most 7, so the second witness must be the other tight column \(z\). For \(a=4,r=9\), the allowed nonconstant degrees 2 and 7 both fail \(a\le j_z\le r-a-1=4\). For \(a=4,10\le r\le12\) the only positive possible tight degree is \(r\), again too large. For \(a=5,r=11,12\) the allowed lists avoid \([5,r-6]\). In every case the interval is empty of realizable degrees. Hence \(r\ge13\). The residual floor is \(r-d-1\ge\lfloor(r-1)/2\rfloor\ge6\). Including nontight directions, the totals are at least \(5n+24\) complete and \(2n+12\) residual edges on this branch.

The numerical 72 cutoff here is a clean sufficient gap, not claimed optimal. The first cut can be used without imposing that gap; all cuts retain the near-tight branches rather than dropping them. The next proof obligation is to insert the joint witness selectors into the rank/entropy system at \((m,D)=(161,80)\) and search for exact contradictions on the surviving branches, starting with the two-degree-79 cooccurrence branch. Do not infer a new size cutoff from a local mask enumeration.

## Replay

Run the following with Node.js (no packages). The universe is all union-closed upper layers of \(a\) rows on \(a-1\) padded bits containing the top, all size-\(r-a\) subsets of their intersection closure for the lower layer, and all stabilizer masks. Embed any profile using fewer than \(a-1\) types by padding with always-present bits; these do not change any nonconstant frequency.

```js
const census = function(a,r){
const d=a-1, top=(1<<d)-1;
const sets=(xs,k,f,p=0,sel=[])=>{if(!k){f(sel);return}for(let i=p;i<=xs.length-k;i++)sets(xs,k-1,f,i+1,[...sel,xs[i]])};
const mask=(xs)=>xs.reduce((s,v)=>s|(1<<v),0);
const patterns=[...Array(top+1).keys()], small=patterns.slice(0,-1);
let profiles=0, degrees=new Set();
sets(small,a-1,rest=>{
 const Q=[...rest,top], qi=mask(Q);
 if(Q.some(q=>Q.some(p=>!(qi>>>(q|p)&1))))return;
 let K=new Set([top]);for(const q of rest)for(const p of [...K])K.add(p&q);
 const G=patterns.filter(g=>Q.every(q=>qi>>>(q|g)&1));
 sets([...K],r-a,B=>{
 const bi=mask(B);
 if(B.some(b=>B.some(c=>!(bi>>>(b|c)&1))||Q.some(q=>!(qi>>>(q|b)&1))))return;
 const good=G.filter(g=>B.every(b=>qi>>>(b|g)&1));
 if(!good.length||good.reduce((t,g)=>t&g,top))return;
 profiles++;
 for(let j=0;j<d;j++){
   const w=good.filter(g=>!(g>>>j&1));
   if(!w.length||w.reduce((t,g)=>t&g,top))continue;
   const n=[...Q,...B].filter(q=>q>>>j&1).length;
   if(n===r||n===0)continue;
   degrees.add(n);
 }
 });
});
return {a,r,profiles,degrees:[...degrees].sort((x,y)=>x-y)}
};
const expected = [
  [3,7,1,[]], [4,9,49,[2,7]], [4,10,18,[]], [4,11,4,[]],
  [4,12,1,[]], [5,11,4973,[1,2,4,7,9,10]], [5,12,3403,[1,2,10,11]]
];
for (const [a,r,p,ds] of expected) {
  const row=census(a,r);
  if (row.profiles!==p || String(row.degrees)!==String(ds)) throw Error(JSON.stringify(row));
  console.log(a,r,p,ds.join(','));
}
```
