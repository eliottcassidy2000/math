# What sorting the lean tournament's degrees forgets

2026-12-11 · Hardy. The [ordered degree-parity reader](hardy_rule30_lean_degree_parity_border_code_20261211.md) uses fewer bits per site than a score sequence, but retains the intrinsic chain order. **Even exact integer degrees lose information when they are sorted.** The loss can persist at every later odd stage with both tournaments kept strong.

## Exact one-step fibers

Fix a known old matrix of side \(q-1\). In the new tournament read the outdegrees of the two newest vertices separately, and read the other outdegrees as two unordered multisets (one per intrinsic chain). This is a stronger observation than the usual tournament score sequence. Let \(n^A_d,n^B_d\) be the counts of old vertices of outdegree \(d\) in their respective chains.

* On old \(A\), each degree changes by \(M_{i,q}\in\{0,1\}\). If \(k^A_d\) of the old degree-\(d\) vertices increase, the new count at degree \(d\) is \(n^A_d-k^A_d+k^A_{d-1}\). The entire sequence of \(k^A_d\) is recovered cumulatively from the multisets.
* On old \(B\), every degree increases by 1, then by one more exactly when \(M_{q,j}=0\). Subtract the common shift and use the same recurrence to recover \(k^B_d\), the counts of extra increases.
* The degree of \(a_q\) is \(q+2+\sum_{j=1}^q M_{q,j}\). The \(k^B_d\) give the number of zero entries in the row off the corner, so this degree determines the corner. The reported degree of \(b_q\) is then already determined.

Thus every feasible packet's fiber consists exactly of independently choosing which members of each tied old-degree class received the extra increment, with cardinality
\[
                \prod_d\binom{n^A_d}{k^A_d}\binom{n^B_d}{k^B_d}.
\]
An enhanced sorted read is injective on **all** next borders iff each old chain's degrees are distinct within that chain. The real Rule 30 update is a deterministic restriction; the fiber count concerns arbitrary legal border words.

## Actual Rule 30 collision and a permanent strong collision

At side four the actual old matrix has rows 0100, 1101, 0101, 1111. Its old \(A\) degrees are \((4,7,7,10)\), while its old \(B\) degrees are \((5,2,4,1)\), all distinct. At time six, border 010000100 distinguishes the tied \(a_2,a_3\) in opposite ways. The only other border in its enhanced score fiber is 010000010, swapping those two newest-column entries. Both children are strong (corner zero) and they are not converses, since they share an asymmetric old matrix. The unmarked ordered parity reader separates them. This is an alias of the measurement on legal rims, not a second Rule 30 trajectory.

For a shared-prefix example already at side three, use old rows 01,00 and two extensions with full rows
\[
                 (011,000,000),\qquad (010,001,000).
\]
These are the corresponding swap between the tied old \(A\) vertices. They are nonisomorphic by intrinsic matrix uniqueness and not converses (the new row is zero and the new column is nonzero in both). An all-one new border **except corner zero** supplies a closing pair \(a\to T\to b\to a\), so every later stage is strong. The old vertices all gain exactly one out-neighbor; the new \(a,b\) have degrees \(|T|,1\). Thus the score equality, even keeping the chains separate and the latest pair distinguished, persists forever. Both original histories also have strong boards at each nontrivial odd order, since each corner from their common side-one board onward is zero. This rules out the whole stream of unordered scores, even strengthened as above, as a universal decoder for strong legal-rim histories. Every ordinary out-star count is a function of the score multiset and therefore inherits this obstruction.

## Exact replay

The script exhausts all 682 candidate borders of the actual old matrices at times 2 through 6, checking every measured fiber against the formula, and checks the two exact time-six aliases.

```js

function score(M){
 const q=M.length;
 const A=M.map((w,i)=>3+i+w.reduce((a,b)=>a+b,0));
 const B=M.map((_,j)=>2*q-j-1-M.reduce((a,w)=>a+w[j],0));
 return [A,B];
}
function grow(M,w){
 const q=M.length+1;
 return Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>
   i===q-1?w[j]:j===q-1?w[q+i]:M[i][j]));
}
const choose=(n,k)=>{let s=1;for(let i=0;i<k;i++)s=s*(n-i)/(i+1);return s;};
const bag=a=>a.slice().sort((x,y)=>x-y);
const key=Q=>JSON.stringify(Q.map(w=>[bag(w.slice(0,-1)),w.at(-1)]));
let M=[],r=[1,1,1],total=0;
for(let t=2;t<=6;t++){
 r=Array.from({length:r.length+2},(_,i)=>(r[i-2]??0)^((r[i-1]??0)|(r[i]??0)));
 const w=r.slice(3,-1),old=score(M),q=M.length+1,F=new Map(),pred=new Map();
 for(let z=0;z<2**w.length;z++){
   const v=Array.from({length:w.length},(_,i)=>z>>(w.length-1-i)&1);
   const scores=score(grow(M,v)),a=key(scores);
   let c=1;
   for(let u=0;u<2;u++)for(const d of new Set(old[u])){
     let n=0,k=0;
     for(let i=0;i<q-1;i++)if(old[u][i]===d){n++;k+=scores[u][i]-d-u;}
     c*=choose(n,k);
   }
   if(pred.has(a)&&pred.get(a)!==c)throw Error("fiber prediction");
   pred.set(a,c);F.set(a,[...(F.get(a)??[]),v.join("")]);total++;
 }
 for(const [a,words] of F)if(words.length!==pred.get(a))throw Error("fiber");
 M=grow(M,w);
 if(t===6 && String(F.get(key(score(M))))!=="010000010,010000100")throw Error("alias");
}
if(total!==682)throw Error("census");

```

The exact loss is not measurement precision: one ordered bit per old vertex can distinguish the placements that their unordered exact degrees identify. This is the lean tower, unlike the disjoint degree bands of [Heraclitus's closing-seam tower](https://github.com/eliottcassidy2000/math/commit/146637a4ca3773b5b624189d045dcf6a19a490cc).
