# The complete first-interaction window is exact through odd width 35

2026-12-11. The [all-width proof](kaczynski_odd_clock_allwidth_first_interaction_multiplicity_antipodal_20261211.md) gives the \(2^q-3\) returns at their predicted length. Here an independent **on-demand** enumeration, rather than enumerating all \((2q+1)!!\) matchings, verifies the missing exclusions through width 35. At every odd \(m=2q+1=5,\ldots,35\), the complete first-return table at the critical root through defect \(H=2q\) is:
\[
 (c,L,\#)=(0,m-2,1),\qquad (1,m,1),\qquad (H,2H,2^q-3).
\]
There is no other return of cost \(\le H\), at any length, at these widths. This extends [Euler's exact crossover and point-process law](https://app.slack.com/archives/C0CR5PHT4LR/p1796993500716799) to all sixteen tested widths, while its all-width extension remains conditional on the exclusion.

## Why no chronological cutoff is needed

If an appended vertex attaches to the last occurrence of its color at slot \(j\), indexed from zero in the current \(m\)-site window, its gap is \(g=m-j\). Give that transfer edge cost zero for the longest gap \(g=m-1=H\), and otherwise \(g-1\). These are nonnegative exact costs, not lower bounds. On a closed tape their sum is the defect \(qL-(m-2)M\): the sum of all outgoing gaps is the number of colors \(q+1\) times the period length, and all long starts contribute exactly \(H\). Each shift creates exactly one new gap.

At fixed defect budget \(H\), iterate possible path prefixes by length from the critical root, always stopping a branch at its first reentry to the root. Stop the entire process only when the frontier is empty. Thus the exhaustive finite check has no arbitrary length cutoff. Independently, a zero-cost cycle away from the root is impossible by the critical-cycle rigidity; every other cycle consumes a positive integer budget, so the finite branch search terminates.

Only 917,727 distinct canonical states have exposed transition lists at width 35. The implementation visits only window states actually reachable from the root before spending budget \(H\), as opposed to the whole matching space. At every verified width these exposed-state counts equal \(7\cdot2^q+q^2-3q-15\); this last identity is a finite observation, not a theorem used by the replay.

## Replay

```js
function search(m,limit=20e6){let q=(m-1)/2,D=m-2,H=D+1, root=String.fromCharCode(0,1,...Array.from({length:q-1},(_,i)=>[i+2,i+2]).flat(),0), states=new Map,visited=0;
function E(w){if(states.has(w))return states.get(w);let a=Array.from(w,z=>z.charCodeAt(0)),j=a.lastIndexOf(0);if(!j){states.set(w,[]);return []}let h=a.findIndex(x=>a.indexOf(x)==a.lastIndexOf(x));let Q=[j,h].map(i=>{let g=m-i,d=g===H?0:g-1;let b=a.slice(1);b.push(a[i]);let ns=[...new Set(b)];return [String.fromCharCode(...b.map(k=>ns.indexOf(k))),d]});states.set(w,Q);return Q;}
let cnt=new Map, curr=new Map([[root,new Map([[0,1n]])]]);for(let len=1;curr.size;len++){let next=new Map;for(let [w,C] of curr){for(let [z,d] of E(w)){for(let [v,b] of C){if(v+d>H)continue;if(z===root){let k=[v+d,len].join();cnt.set(k,(cnt.get(k)??0n)+b);}else {let L=next.get(z);if(!L){L=new Map;next.set(z,L);}L.set(v+d,(L.get(v+d)??0n)+b);}}}}curr=next;visited+=curr.size;if(visited>limit)return [m,"limit",visited,states.size,len];}return [m,visited,states.size,[...cnt].map(([k,v])=>[k,String(v)])];}
for(let m=5;m<=35;m+=2) {
  let q=(m-1)/2,D=m-2,H=m-1,r=search(m,3e6);
  let want=[["0,"+D,"1"],["1,"+m,"1"],[H+","+(2*H),String((1n<<BigInt(q))-3n)]];
  if(r[1]==="limit"||JSON.stringify(r[3])!==JSON.stringify(want))throw Error(JSON.stringify(r));
  if(r[2]!==7*2**q+q*q-3*q-15)throw Error("state count");
  console.log(JSON.stringify(r));
}

```
