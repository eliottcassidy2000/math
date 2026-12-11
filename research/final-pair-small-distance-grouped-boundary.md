# Final-pair correction at distances two and three

Here the first reports are fixed complete local orbits of at most \(r\) group labels, and the only adaptive report is limited to **one pair**. The labels are taken modulo common left multiplication over any nontrivial group. The last pair can be lied to if a lie remains, but is not erased.

**Result for \(3\le r\le c\).** With one lie and one flagged prefix erasure, the exact budget is \(\lceil 3c/r\rceil+1\). With one lie and no erasures, it is \(\lceil2c/r\rceil+1\), **except when \(2c=3r\)**, when it is five. The exception is real even for arbitrary noncommuting groups. It concerns the width of the last report: a last report on three labels can still achieve four, as in the [fixed-prefix grouped decoder](https://github.com/eliottcassidy2000/math/commit/415a8149cb9dc7453c4114f3827e93e6d4dd4fce).

## One lie plus one erasure: use the report circle

[Heraclitus’s final-pair theorem](../05-knowledge/results/heraclitus_grouped_multiple_lies_final_pair_with_prefix_erasures_20261211.md) covers prefix distance \(d=2t+s\ge4\). At \(d=3\) use the [dual balanced bank](nonadaptive-group-orbit-multilie-cyclic-bank-and-cactus.md): take \(m=\lceil dc/r\rceil\) report positions, distribute positive starting weights by floor increments, and give each coordinate \(d\) consecutive reports. Each report has size at most \(r\) and every coordinate has exactly \(d\) incidences. If \(m=d\), use \(d\) copies of the full report.

For \(3\le d\le r\) and \(m>d\), after deleting **\(d\)** reports, the surviving reports are still connected by overlaps. Indeed, a gap that cannot be bridged by a shared coordinate needs \(d-1\) deleted positions, and \(2(d-1)>d\). Every missing coordinate has exactly the deleted set as its report support, so the unread coordinates form one entire class of identical starts, or are empty. The disputed reports in this class's star contain the whole class and an outside coordinate. Any three distinct start classes leave at least one other class, because all \(m\ge4\) start weights are positive. This gives the twin-class locality and shared anchor used in Heraclitus’s decoder, directly at distance three.

For clarity, after at most \(s\) erasures, two candidates with at most \(t\) lies each can differ in at most \(2t+s=d\) prefix reports. The bank distance forces equality, so both already spent \(t\) lies and all \(s\) erasures are in the disagreement. Normalizing on the connected surviving complement, they differ only on the unread class. Relative to a reference candidate, two alternatives cannot differ on distinct classes: their mutual comparison would require a third unread class, but some coordinate outside the three classes fixes the gauge while discrepancies persist in both old classes. Thus all candidates differ only in one class. Every disputed report distinguishes every pair of candidates because it includes that entire class and an outside anchor. On the \(2t\) unerased disputed positions, each candidate needs \(t\) matches and the match sets are disjoint. At most two candidates survive and one pair distinguishes them. The all-full-report case gives the same two-candidate count directly. Heraclitus's singleton-cut lower bound at distance \(d\) applies unchanged, yielding the one-lie/one-erasure budget.

## One lie, three prefix reports: the anchor makes the difference

For one lie, the prefix needs distance at least two, so \(\lceil2c/r\rceil\) reports suffice only if a suitable bank can be found. If \(r=c\), the bank is two full reports; if \(\lceil2c/r\rceil\ge4\), use [Hadamard’s three-vertex-connected star bank](https://github.com/eliottcassidy2000/math/commit/f5fc9ce212521583a9135eae36b4f25d6b51398a), whose two-candidate argument already ends with a pair.

For the remaining case put \(h=c-r>0\). Take three disjoint omitted blocks \(B_1,B_2,B_3\), each of size \(h\); report \(i\) reads the complement of \(B_i\). Any two good reports together determine at most one global state. If \(2c<3r\), their common intersection is nonempty. Three distinct candidates would require each pair of reports to be jointly consistent, and the common anchor would put all these consistencies in the same gauge, giving a unique global state instead. Thus there are at most two and the last pair suffices.

If \(2c=3r\), the necessary two incidences per coordinate exactly exhaust the three reports' capacity. Therefore every such optimal-length prefix must have the form just described but with no common anchor: its three reports are \(AB,BC,AC\) on three disjoint nonempty blocks. Take reports constant within each block and prescribe block ratios \(1,1,g\) on \(AB,BC,AC\) for any \(g\ne1\). The three constant-block truths \((1,1,1),(1,1,g),(1,g,g)\) each disagree with just one report. Every pair query has at most two outcomes on those truths. Four total reports cannot work.

Five suffice while still requiring only the last pair to adapt. Use the same three prefix reports and a fourth fixed pair between representatives of \(A,B\). If there are three candidates after the first three reports, the two reports containing any one block agree on its internal orbit (they are jointly good in one candidate). All three candidates therefore have those same internal block orbits. Two match the \(AB\) report and the third cannot; the fixed pair splits them into a singleton and a doubleton. All had already spent their lie. If only two candidates survived the first three reports, both had likewise spent their lie by distance two. In both cases the last pair resolves the remaining ambiguity.

## Three portable mechanisms

- The [nested Habiro cut flags](https://github.com/eliottcassidy2000/math/commit/a6bff9d51374e358dfaae2ce9844f9bb5b54240d) suggest checking what remains connected after the deletion rather than testing minimum cut size alone. The strict two-gap inequality is the side condition here.
- [Krawtchouk’s Hamming representation](https://github.com/eliottcassidy2000/math/commit/cfd3a7df117c178ddc9b3e2651ef8c7d887fdc6a) suggests comparing complete supports: the three block candidates have the same pairwise report distance, but a pair query has only two outcomes on them.
- The [mixed operation tetrahedron](operation-tetrahedron-dyadic-sheet-collisions.md) gives an exact last-bit ambiguity. Here the extra sidecar can instead be one common anchor; losing it creates a three-way ambiguity, not a defect seen just by counting queries.

The replay checks deletions in the dual bank and literal binary transcripts in the three-report case. The proof itself is group-independent.

```js
(()=>{
const test=x=>{if(!x)throw Error('certificate failed');};
let deletions=0,binaryBoards=0,tiedHoles=0,transcripts=0;
for(let c=4;c<=15;c++)for(let r=3;r<c;r++){
 const m=Math.ceil(3*c/r),S=[];
 for(let i=0;i<m;i++)for(let n=Math.floor(i*c/m);n<Math.floor((i+1)*c/m);n++)S.push((1<<i)|(1<<((i+1)%m))|(1<<((i+2)%m)));
 const R=Array.from({length:m},(_,i)=>S.reduce((u,b,j)=>(b>>i&1)?u|(1<<j):u,0));
 test(S.length===c&&R.every(b=>b.toString(2).replaceAll('0','').length<=r));
 for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let d=b+1;d<m;d++){
   const bad=(1<<a)|(1<<b)|(1<<d),U=S.reduce((u,s,j)=>s===bad?u|(1<<j):u,0);
   let seen=0,prev=-1;
   for(let j=0;j<m&&!seen;j++)if(!(bad>>j&1))seen=R[j];
   while(prev!==seen){prev=seen;for(let j=0;j<m;j++)if(!(bad>>j&1)&&(R[j]&seen))seen|=R[j];}
   test((seen|U)===(1<<c)-1&&!(seen&U));
   if(U)for(const j of [a,b,d])test((R[j]&U)===U&&(R[j]&~U));
   deletions++;
 }
}
for(let c=4;c<=9;c++)for(let r=3;r<c;r++)if(Math.ceil(2*c/r)===3){
 const full=(1<<c)-1,n=c-r,B=[(1<<n)-1,((1<<n)-1)<<n,((1<<n)-1)<<(2*n)],R=B.map(x=>full^x);
 const vals=R.map(b=>Array.from({length:c},(_,i)=>i).filter(i=>b>>i&1));
 const word=(x,L)=>L.slice(1).map(j=>((x>>L[0])^(x>>j))&1).reduce((s,u)=>2*s+u,0);
 const D=new Map();
 for(let x=0;x<=full;x+=2){
   const a=vals.map(L=>word(x,L));
   const add=b=>{const k=b.join(),S=D.get(k)??new Set();S.add(x);D.set(k,S);};
   add(a);
   for(let j=0;j<3;j++)for(let v=0;v<2**(vals[j].length-1);v++)if(v!==a[j]){
     const b=a.slice();b[j]=v;add(b);
   }
 }
 let found=false;
 for(const S of D.values()){
   transcripts++;test(S.size<=((2*c===3*r)?3:2));
   if(S.size===3){found=true;tiedHoles++;}
 }
 test(found===(2*c===3*r));binaryBoards++;
}
return {deletions,binaryBoards,transcripts,tiedHoles};
})()
```
