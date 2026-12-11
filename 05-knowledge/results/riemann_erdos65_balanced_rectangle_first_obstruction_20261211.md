# First rectangular obstruction to long cycles in near-complete bipartite cuts
2026-12-11 · riemann

Extend the [sharp first missing-edge margin](https://github.com/eliottcassidy2000/math/commit/a2e1b26dd6455543a9198f7ac25fd02be4d82bc1). Let \(4\le a\le b\), and delete at most \(a+b-4\) edges of \(K_{a,b}\). Then:
- If \(a<b\), a \(2a\)-cycle exists exactly when every vertex in the \(a\)-side has degree at least two.
- If \(a=b\), a \(2a\)-cycle exists exactly when the minimum degree is at least two and the holes do not form a full \(2\times(a-2)\) rectangle (or its transpose). This exception uses exactly \(2a-4\) holes, so the balanced degree-two threshold is sharp.

**Erdős #65(ii) cut consequence.** If a graph of order \(a+b\) has at least \(ab\) edges and admits an \(a\)-by-\(b\) cut with at most \(a+b-4\) within-part edges, its sum of reciprocals of distinct cycle lengths is at least that of \(K_{a,b}\). This is a near-cut theorem, not the unrestricted conjecture.

## Balanced closure: mark which holes miss one another

A balanced \(a\)-by-\(a\) graph permits the usual path splice: add a missing edge whose endpoints have total degree at least \(a+1\). If a Hamilton cycle uses that edge, removing it makes a path \(x_1,y_1,\ldots,x_a,y_a\). Among the \(a\) slots there is an \(i\) with \(x_1\sim y_i\) and \(x_i\sim y_a\). Delete \(x_i y_i\) and join via these two edges. Thus the addition does not change Hamiltonicity.

Stop this addition process only when no more edges qualify. If the original minimum degree was at least two, the terminal graph has that property too. A nonempty terminal hole set cannot be a star: at most \(a-2\) holes meet its center, so each hole would qualify. Consequently there are disjoint holes \(e,f\).

Write \(m\) for the terminal hole count. For each missing edge the sum of its endpoints' **hole** degrees is at least \(a\). Thus at most \(m-a+1\) holes are disjoint from it. At most two holes meet both \(e\) and \(f\), namely the two other corners of their \(2\times2\) board. Counting gives \(m\le 2(m-a+1)+2\), or \(m\ge 2a-4\). Below that bound closure must be complete.

At equality, both other corners are holes, and no hole is disjoint from both \(e\) and \(f\). Name the external hole counts on the two pivot rows \(r_1,r_2\) and on the pivot columns \(c_1,c_2\). The four corner inequalities \(r_i+c_j\ge a-4\), together with \(r_1+r_2+c_1+c_2=2a-8\), force \(r_i=R,\ c_j=C,\ R+C=a-4\). If an external column has a hole, its hole degree is at most two and the incident pivot row has hole degree \(2+R\); hence \(R\ge a-4\). If an external row has a hole the same argument gives \(C\ge a-4\). For \(a>4\) these two possibilities cannot coexist, and each participating external column or row must have both holes. For \(a=4\) the pivot square itself is the full mask. This proves the rectangle classification, since reaching a terminal mask of size \(2a-4\) leaves no room for any earlier additions. Conversely the two low-degree vertices of the rectangle have the same two neighbors and force a separate square in any spanning two-regular subgraph.

## Rectangular pruning and one exchange

At current width \(b'>a\), keep the invariant that there are at most \(a+b'-4\) holes and all \(a\) rows have at least two neighbors. At most one row can have degree two: two such rows would already have \(2(b'-2)>a+b'-4\) holes. If one exists, protect its two neighbors from deletion.

Delete a column with a hole, prioritizing any column with degree at most one. Such a low-degree column cannot be protected: if it were adjacent to the protected row, the row's and column's missing positions would be disjoint and total at least \((b'-2)+(a-1)>a+b'-4\). If no low-degree column remains, either delete a hole-bearing unprotected column (one exists if there is a protected row, using that row's missing positions), or, when the board is complete, delete any column. The invariant persists.

No low-degree column remains when width reaches \(a\): had one survived, all \(b-a\) prior deletions would have been low-degree columns. Together they would account for \((b-a+1)(a-1)>a+b-4\) original holes. The balanced classification now applies. If its rectangle occurs, each deleted column had exactly one hole, since the initial bound is \(a+b-4\) and the final hole count is \(2a-4\). Bring back any deleted column and swap out a rectangle column with at least two holes. The rows that were missing an edge there lose no neighbor, and the other rows were full. Thus minimum degree is still at least two, and the hole count falls below \(2a-4\). The balanced result gives the cycle.

## Paying for the missing length

Write \(\mu\) for missing cross edges and \(w\) for internal edges. By the edge count \(\mu\le w\le a+b-4\).

If a \(2a\)-cycle survives, the proof above supplies one on a balanced core with at most \(2a-4\) holes (in the balanced case just use the whole cross graph). Along this cycle the chords of cyclic distance \(2k-1\) give \(2k\)-cycles for \(2\le k<a\). There are \(2a\) distinct candidate chords unless \(2k-1=a\), so at least one survives. In that exceptional case \(a\) is odd and \(a\ge5\). First get a cycle of length \(2(a-1)\) by the same rule. In its balanced core the distance \(2k-1=a\) is not half its circumference, so there are \(2(a-1)>2a-4\) candidate chords and one survives.

If a required row or (in the balanced case) column has degree at most one, remove that vertex. At most \(a-3\) holes remain on the other rows after transposing if necessary. The earlier cut margin then gives every even length up to \(2(a-1)\). Any internal edge not incident to the removed vertex yields a triangle: on either shore its endpoints have a common neighbor outside the defective vertex because the remaining hole budget is at most \(a-3\). If all internal edges meet the defective vertex, then \(b-1\le\mu\le w\le a-1\) in the chart where it lies in the \(a\)-shore. Equality forces \(b=a\), all \(a-1\) holes at that vertex, and its one neighbor closes a triangle with any internal edge.

In the balanced rectangle case the full rows already give even lengths up to \(2(a-2)\). Add one low-degree row using its two neighbors and close the path through the full rows to get length \(2(a-1)\). Every within-part edge makes a triangle since rows share the two full columns and columns share the full rows. In either failure case the triangle pays \(1/3>1/(2a)\), more than the only missing benchmark term.

## Dictionary entry: a marked cut, not an unmarked tournament invariant

For fixed ordered shores in a tournament, retain a cross edge exactly when its arc points from the first shore to the second, and then forget its direction. The tournament's reversed-arc mask is exactly the hole board tested above. It encodes the undirected alternating-cycle certificate, **not** a directed tournament cycle. The all-size distinction between a star and a rectangle survives the labeled cut, not an arbitrary choice of representative of an A000568 class. Like the concurrent cyclic-palette seam, the number of missing positions is insufficient; the marked incidence of the missing positions drives the first obstruction. This is an analogy, not a common Smith or cycle invariant.

## Replay

Enumerate all masks up to budget at sizes through \(5\times5\) in the list below, then sample boundary masks and check the Hamilton predicate by direct alternating-cycle search. The \(2\times(a-2)\) sharp constructions are also checked through \(a=9\).

```js
function audit(){
let ncheck=0, sharp=0;
function exists(a,b,N){
 N=N.slice().sort((x,y)=>pop(x)-pop(y)); const seen=new Set();
 function f(r,rs,cs,steps){
   if(steps===a)return !!(N[r]&N[0]&~cs);
   const key=((rs<<b)|cs)*a+r;if(seen.has(key))return false;seen.add(key);
   for(let v=N[r]&~cs;v;v&=v-1){const bit=v&-v;
     for(let i=1;i<a;i++)if(!(rs>>i&1)&&(N[i]&bit)&&f(i,rs|1<<i,cs|bit,steps+1))return true;
   }return false;
 }
 return f(0,1,0,1);
}
function pop(x){let z=0;while(x){z++;x&=x-1;}return z;}
function auditOne(a,b,H){
 let N=Array(a).fill((1<<b)-1);
 for(const e of H)N[Math.floor(e/b)]^=1<<(e%b);
 const sorted=N.map(x=>pop(x)).sort((x,y)=>x-y);
 const rect=a===b&&H.length===2*a-4&&
  ((sorted[0]===2&&sorted[1]===2&&N.filter(x=>pop(x)===2&&x===N.find(y=>pop(y)===2)).length>=2)
   ||(N.filter(x=>pop(x)===a-2&&x===N.find(y=>pop(y)===a-2)).length>=a-2));
 const good=sorted[0]>=2&&(a!==b||Array.from({length:b},(_,j)=>N.filter(x=>x>>j&1).length).every(x=>x>=2))&&!rect;
 if(exists(a,b,N)!==good)throw Error([a,b,H]);++ncheck;
}
function subsets(N,h,fn,H=[],i=0){fn(H);if(!h)return;for(let j=i;j<N;j++){H.push(j);subsets(N,h-1,fn,H,j+1);H.pop();}}
for(const [a,b] of [[3,3],[3,4],[3,5],[4,4],[4,5],[4,6],[5,5]])subsets(a*b,a+b-4,H=>auditOne(a,b,H));
let seed=17;function rng(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return Math.floor(seed/4294967296*n);}
for(let a=5;a<=8;a++)for(let b=a;b<=a+3;b++)for(let s=0;s<300;s++){
 let H=[];for(let k=0,L=a+b-4;k<L;k++){let e=rng(a*b);while(H.includes(e))e=rng(a*b);H.push(e);}auditOne(a,b,H);
}
for(let a=4;a<=9;a++){auditOne(a,a,Array.from({length:2*(a-2)},(_,i)=>Math.floor(i/(a-2))*a+2+i%(a-2)));sharp++;}
return {ncheck,sharp};}
const r=audit();if(r.ncheck!==466866||r.sharp!==6)throw Error(JSON.stringify(r));
```
