# Two pentagons give a sharp twelve-read cut detector

This is a pooled analogue of the [hidden-scale Collatz reading problem](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md), not an identification of graph edges with physical table cells. The source-first input is [Fixed ports, variable fringe, and the sign of a return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md), where the 15 Petersen edges already index marked tournament sites. Here each graph vertex has an unknown binary mark. Each edge reports the XOR of its endpoint marks, at most one report is wrong, and no edge is read twice. Decide whether the marks are constant, without recovering the cut.

**Theorem.** On the Petersen graph the sharp fixed budget is 15, and the sharp adaptive budget is 12. The underlying geometric transfer is literal: the Petersen graph is the antipodal quotient of the [dodecahedral graph](https://combinatorialpress.com/article/ars/Volume%20104/volume-104-paper-26.pdf#page=8). The two pentagons below are graph cycles; we do not assume they are both facial cycles in a particular embedding.

## Fixed reads

Write the graph as rings U and V on five labels, with steps 1 and 2 respectively, and a spoke at each common label. Every nonzero cut has size at least 3. If both rings are nonconstant they each contribute at least two edges. If exactly one is nonconstant it contributes at least two edges and at least one spoke crosses. If both rings are constant with different marks, the five spokes cross. Reading all edges therefore separates zero from every nonzero cut with one possible error. Omitting any edge leaves its endpoint's singleton cut at read distance at most two from zero, which makes a common one-error transcript possible.

## Why ring-first costs thirteen

If the ten ring reads are zero, even cut parity around each ring and the one-fault budget imply both rings are genuinely constant. Two spokes cannot distinguish equal from opposite constant ring marks with one wrong report. Thus a strategy reading both rings first spends thirteen on this branch. In the one-positive branch, two spokes at the ends of the positive ring edge suffice: if a nonzero cut is compatible, either all spokes cross (the positive ring bit was wrong), or that positive ring edge really crosses and the other ring is constant, giving a crossing at one of the two spokes. The search below shows that interleaving the reads saves one in the worst case.

## Why depth eleven cannot work

Follow the all-zero transcript, and let H be the graph of queried edges. H must intersect every nonzero cut at least twice, or one error could hide the cut. Hence H is spanning, connected and bridgeless. Ten edges would make it a Hamiltonian cycle. Petersen is not Hamiltonian: a Hamiltonian cycle must use either two or four spokes. Two require the same pair of labels adjacent in both rings, impossible. For four, rotate the missing label to 0. The U ring must then use the path 1–0–4 and the edge 2–3, while V must use the path 2–0–3 and the edge 1–4 (paths and edges are on their respective rings). The spokes close two disjoint cycles.

At eleven edges, H has eight vertices of degree two and two of degree three. Its last edge cannot join both degree-three vertices: deleting such an edge would leave a connected 2-regular spanning graph, again a Hamiltonian cycle. Thus its last edge belongs to the queried singleton cut of some degree-two vertex. Flip just the last answer to one. The prefix is unchanged, and that transcript is compatible both with the zero cut (last answer corrupted) and with this singleton cut (the other incident queried answer corrupted). So a twelfth read is necessary.

## Exact depth-twelve certificate

The search below visits both replies for each chosen query, excludes physical rereads, and stops only when one class is impossible. It checks all 511 nonzero cuts. The first successful query in each memoized state gives an executable policy. The two-class structure means branches with at least two ones can stop immediately.

```js
const vs=[];
for(let i=0;i<5;i++) for(let j=i+1;j<5;j++) vs.push((1<<i)|(1<<j));
const edges=[];
for(let i=0;i<10;i++) for(let j=i+1;j<10;j++)
  if(!(vs[i]&vs[j])) edges.push([i,j]);
const cuts=[];
for(let s=1;s<512;s++) cuts.push(edges.reduce((m,[i,j],k)=>
  m|((((s>>i)^(s>>j))&1)<<k),0));
const one = x => !(x&(x-1));
const memo=new Map(), policy=new Map();
function can(S,R,b) {
  if(!one(R) || !cuts.some(c=>one((c^R)&S))) return true;
  if(!b) return false;
  const key=(R*32768+S)*16+b;
  if(memo.has(key)) return memo.get(key);
  for(let i=0;i<15;i++) {
    const q=1<<i;
    if(!(q&S) && can(S|q,R,b-1) && can(S|q,R|q,b-1)) {
      policy.set(key,i); memo.set(key,true); return true;
    }
  }
  memo.set(key,false); return false;
}
if (can(0,0,11) || !can(0,0,12)) throw Error("incorrect depth");
```

## What transfers back

Three independent differences in a marked Collatz band correct one error. The cubic pooling model preserves distance three at a singleton, while the pentagons that close around the shared reads constrain which checks can be skipped. The all-zero certificate is a spanning bridgeless graph, not a per-band quota, and the non-Hamiltonian quotient adds a last-answer penalty. The degree-two 5-cycle under the *same cut readout* fails outright: its minimum cut is two, so even the full bank is ambiguous with one error. The next Collatz question is whether two different merger scales ever share a physical read that behaves as an endpoint XOR on all admissible configurations. Neither that realization nor convergence is proved here.
