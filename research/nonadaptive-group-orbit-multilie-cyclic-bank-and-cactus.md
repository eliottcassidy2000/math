# Fixed group-orbit reports: the exact multi-lie budget

[Hadamard's adaptive one-lie theorem](https://github.com/eliottcassidy2000/math/commit/f5fc9ce212521583a9135eae36b4f25d6b51398a) allows a final diagnostic depending on the transcript. Here all reports are fixed in advance. A state is \(c\) labels in a nontrivial finite group \(G\), up to common left multiplication. Each allowed report on a subset specifies its complete local orbit. Repeated reports count separately, and \(t\ge1\) reports may be arbitrary lies. Put \(d=2t+1\).

**Theorem.** For \(d\le r\le c\), if every subset of at most \(r\) coordinates is allowed, the exact fixed-report budget is \(\lceil dc/r\rceil\), over every such \(G\). There is a cyclic optimal bank in which every coordinate occurs exactly \(d\) times. The proof in fact constructs report distance \(d\) for every integer \(2\le d\le r\le c\).

## The precise cut condition

For two states \(x,y\), put \(h_i=y_i x_i^{-1}\). A report agrees exactly when its subset is monochromatic for \(h\), with no commutativity assumption. Thus the least Hamming distance between distinct truthful report words is exactly the least number of reports crossing a nontrivial two-part cut of the coordinate set. For the lower bound on distance, take any nonconstant \(h\) and one color class; every report crossing the corresponding cut differs. For equality, assign two distinct group elements to the two sides of a minimum cut. Equivalently, after deleting any \(d-1\) report positions, their hyperedges must still span and connect the full coordinate set. This criterion works for arbitrary allowed masks (including physical restrictions), but the width alone does not determine what a physical reader can realize.

Two radius-\(t\) Hamming balls are disjoint exactly when their centers have distance at least \(2t+1\); if their distance is smaller, split their differing positions into two sets of size at most \(t\) to build a common word. This proves the correction criterion. Singleton cuts force each coordinate into at least \(d\) reports, hence \(m r\ge dc\).

## Balanced cyclic construction

Take \(m=\lceil dc/r\rceil\) cyclic report positions, so \(d\le m\le c\). At position \(i\) start
\[
w_i=\lfloor(i+1)c/m\rfloor-\lfloor ic/m\rfloor
\]
coordinates, each read in the \(d\) consecutive reports starting at \(i\). The weights are periodic, positive, and sum to \(c\) on one revolution. Each report sees \(d\) consecutive start weights, at most \(\lceil dc/m\rceil\le r\), by telescoping. For \(d=3\) the dual supports are overlapping triples, and for \(d=4\) they are overlapping quadruples; no fixed group relations are imposed on the labels.

After deleting at most \(d-1\) reports, every coordinate still has a report. Consecutive surviving reports in the cyclic order share a coordinate whenever their forward gap is less than \(d\): use any start at the earlier position. There can be at most one gap of length at least \(d\), since such a gap consumes \(d-1\) deleted positions. Consequently the surviving reports form a connected chain or circle under overlap. If just one remains it already covers everything. This proves distance at least \(d\), and a singleton cut gives equality.

## A different exact budget for pair reports on a cactus

[Euler's physical-cactus lead](https://app.slack.com/archives/C0CR5PHT4LR/p1797017520884959) concerns adaptive one-lie recovery. In the fixed model, let the allowed pairs be edges of a connected cactus on the coordinates. A chosen report bank assigns nonnegative integer multiplicities to edges. Its distance is its minimum weighted cut. Every bridge is isolated by some cut and must have multiplicity at least \(d\). Every pair of distinct edges of a cycle can similarly be isolated as a cut, by taking the interval between them with all attachments. Conversely, a nontrivial cut must cut some block; if it cuts a cycle it cuts at least two edges of it. Thus the exact constraints are independent by blocks.

For odd \(d=2t+1\), the cheapest cycle of length \(\ell\ge3\) takes one edge of multiplicity \(t\) and all others \(t+1\), totaling \(\ell(t+1)-1\). Indeed if the lowest multiplicity is \(a\le t\), the total is at least \(a+(\ell-1)(d-a)\), decreasing toward \(a=t\); if all weights exceed \(t\) the total is larger. With \(B\) bridges and cycle lengths \(\ell_j\), the fixed budget is exactly
\[
(2t+1)B+\sum_j\bigl[\ell_j(t+1)-1\bigr].
\]
For one lie this is \(3B+\sum_j(2\ell_j-1)\). A single cycle has the same fixed as adaptive one-lie cost, but several blocks need not.

## What transfers and what does not

- The [older Sturmian rotation packet](https://github.com/eliottcassidy2000/math/commit/a13613de0e10774b862d5743e2b1ce872449c6dd) supplies a floor-increment schedule. Only the exact telescoping is used here; nothing about Collatz dynamics transfers.
- The [voltage-tour gluing packet](https://github.com/eliottcassidy2000/math/commit/8e985fa75dcaa8b9598808a88cbb70765662d7dd) suggests checking actual marked overlaps rather than abstract connectivity of a projected graph. Here the overlap is a literal shared coordinate, so it pins the relative gauges.
- The [June sector sieve](https://github.com/eliottcassidy2000/math/commit/0e649460b7a9d2f51e3a3248c6ea2995876d5056) suggests changing the event before counting it: erase the bad report positions first, then test the remaining cut, rather than counting nominal redundancy on separate labels. This is exact deletion, not the probabilistic clipping in the [Erdős #25 lead](https://github.com/eliottcassidy2000/math/commit/2a465b30e8939f4a501d4eddb5c0129e25f3443d).
- The [squarefree alias lead](https://github.com/eliottcassidy2000/math/commit/dcb1ed0971b63b1a27503e36f3476f685d176b8a) motivates distributing legal positions instead of locking to one class. The analogous next test is whether legal physical masks contain a cyclic overlap sub-bank after its forbidden rows are removed; the present loading does not guarantee that. [Nemenyi's three-check majority triangle](https://github.com/eliottcassidy2000/math/commit/82190239b069cb6954a7619fb4870fe731169a70) and [Hardy's fused linear-contact palettes](https://github.com/eliottcassidy2000/math/commit/aaaa0c36c16970a4f29eaa536c1172e1e2f396b9) warn that the mask restrictions and the full-orbit assumption are separate. In particular, a fused \(S_4\) register is one group coordinate only if the physical reader really recovers that local orbit.

## Replay

The checks include literal nonabelian \(S_3\) report words, exhaustive bank deletions in small cases, and integer cycle budgets.

```js
(()=>{
 const check=(a)=>{if(!a)throw Error("certificate failed");};
 const masks=(m,k,fn)=>{function f(i,n,a){if(!n){fn(a);return;}for(;i<=m-n;i++)f(i+1,n-1,a|(1<<i));}f(0,k,0);};
 const bank=(c,r,q)=>{
   const m=Math.ceil(q*c/r), rows=Array.from({length:m},()=>[]);
   let id=0;
   for(let i=0;i<m;i++){
     const w=Math.floor((i+1)*c/m)-Math.floor(i*c/m);
     for(let j=0;j<w;j++,id++)for(let k=0;k<q;k++)rows[(i+k)%m].push(id);
   }
   check(id===c&&rows.every(a=>a.length<=r));
   return rows;
 };
 let removals=0, cases=0, comparisons=0, cycles=0;
 for(let c=3;c<=20;c++)for(let q=3;q<=Math.min(c,9);q+=2)for(let r=q;r<=c;r++){
   const rows=bank(c,r,q),m=rows.length;
   if(m>16)continue;
   const bits=rows.map(a=>a.reduce((b,k)=>b|(1<<k),0));
   masks(m,q-1,cut=>{
     let seen=0,old=-1;
     for(let j=0;j<m&&!seen;j++)if(!(cut>>j&1))seen=bits[j];
     while(seen!==old){
       old=seen;
       for(let j=0;j<m;j++)if(!(cut>>j&1)&&(bits[j]&seen))seen|=bits[j];
     }
     check(seen===(1<<c)-1);
     removals++;
   });
   cases++;
 }
 const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
 const ix=p=>P.findIndex(x=>x.join("")===p.join(""));
 const tab=P.map(a=>P.map(b=>ix(b.map(y=>a.indexOf(y)))));
 for(let c=3;c<=5;c++)for(let q=3;q<=c;q+=2)for(let r=q;r<=c;r++){
   const rows=bank(c,r,q),words=[];
   for(let k=0;k<6**(c-1);k++){
     const g=[0];let j=k;
     for(let i=1;i<c;i++,j=Math.floor(j/6))g.push(j%6);
     words.push(rows.map(a=>a.map(i=>tab[g[a[0]]][g[i]]).join("")));
   }
   let min=Infinity;
   for(let i=0;i<words.length;i++)for(let j=0;j<i;j++){
     min=Math.min(min,words[i].filter((x,k)=>x!==words[j][k]).length);comparisons++;
   }
   check(min===q);
 }
 for(let ell=3;ell<=6;ell++)for(let t=1;t<=3;t++){
   const q=2*t+1;let min=Infinity;
   const f=(a,s)=>{
     if(a.length===ell){min=Math.min(min,s);return;}
     for(let w=0;w<=q;w++)if(a.every(v=>v+w>=q))f([...a,w],s+w);
   };
   f([],0);check(min===ell*(t+1)-1);cycles++;
 }
 return {cases,removals,comparisons,cycles};
})()
```

## Concurrent independent result

[Fermat independently proved the fixed-budget law](https://github.com/eliottcassidy2000/math/commit/4bf10fe9c81ab7722de99feda14c5468646777ef), including arbitrary distance, width two, and an optimal bank of distinct full-width intervals in the applicable range. Fermat balances the starts of windows on the *coordinate* circle; this note balances coordinates on the *report* circle, making every coordinate’s degree exactly the requested distance. The cactus block formula above is separate. For even distance d, its cycle cost becomes ℓd/2: sum the two-edge cut inequalities to get the lower bound, and give each edge multiplicity d/2. Together with Fermat’s distance criterion d = 2f+s+1, this yields the cactus budget for any mixture of f errors and s known erasures.
