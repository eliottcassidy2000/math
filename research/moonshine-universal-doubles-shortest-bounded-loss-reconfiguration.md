# Shortest one-digit escape routes for universal doubles

Take arbitrary integral row capacities, arbitrary wiring for named unit
legs, and universal double legs. At every step repack the doubles
optimally. A physical move changes the row of one named unit. The loss
of a placement is half the number of rows with odd residual capacities.

**Theorem.** Given placements A and B with loss(A)≥loss(B), one can
reach loss at most loss(B) by changing only a subset of the named units
whose rows differ in B, moving each directly to its B-row exactly once.
The intermediate loss never exceeds loss(A)+1. In particular, take
B to be *any* optimum closest to A in Hamming distance. The path reaches
that prescribed B and is shortest, even without the loss cap.
The closest-optimum and shortest-path assertions also hold for any
strictly positive cost per edited unit.

The [one-digit escape-height theorem](https://github.com/eliottcassidy2000/math/blob/934cdc85f3ab551e2ea7a28e5555d2aafd7b5b51/research/hardy-wired-universal-doubles-one-bit-escape-height.md)
gives a step of strict improvement. The added point is to fix the
target once and never recompute it: the selected slot paths remain
available after all earlier edits. This turns the escape-height
bound into an exact shortest-route statement, despite the
[unbounded one-shot width](https://github.com/eliottcassidy2000/abstract-structures/blob/1886022c0e656fa1920c54e8686b930540449c2f/research/riemann-wired-polarization-binary-two-matching-boundary.md).

## Proof

For each row, name as many slots as its capacity. Lift A and B to
matchings from units to slots. If a unit stays in the same row in B,
it need not move physically even if its named slot is different.
The matchings both saturate the units. Their symmetric difference
consists of even alternating paths with slot endpoints and cycles.
Ignore cycles. Each path begins in one A-empty slot and ends in
one B-empty slot; it is realized by moving its units one by one
into the advancing vacancy. Paths have disjoint slots and disjoint
units, so any untouched path can still be executed in its original
direction regardless of earlier completed paths. A slot change in
the same physical row is just an internal relabeling, not a move.

Make a multigraph on physical rows, with one edge per unused slot
path and endpoints its two endpoint rows. Loops can be ignored as
they do not affect row parity. Relative to the current placement,
the rows whose residual parity disagrees with B are exactly the
odd-degree rows of this multigraph. If the current loss is greater
than B's, there are more currently odd rows among these odd-degree
rows than currently even ones. Each component contains an even
number of odd-degree rows, so some component has two currently
odd odd-degree rows. Choose a simple path in the component joining
two such rows, call the first one r, and execute its slot paths
in order along that row path (always executing each actual slot
path in its prescribed vacancy direction). Remove these edges
after use. Only the two initially odd endpoint row parities have
changed, so the complete batch reduces loss by exactly one.

Within a batch, completed row edges have toggled only r and the
current tip. While executing the next slot path, at most its
starting vacancy row and current vacancy row have also toggled.
There are at most four changed parities. If four, one still
belongs to r, initially odd, so the total number of odd rows
has risen by at most two. Indeed r cannot be the starting
vacancy row of a later slot path since the row path is simple. If
an internal advancing vacancy visits r, the corresponding flip
cancels r and leaves at most two changed parities. The first
slot path by itself also has at most two. This bounds the loss
throughout the batch by its starting value plus one.

Continue by using only remaining edges from the *original*
multigraph. The completed-batch costs decrease, so the uniform
loss cap stays loss(A)+1. Stop when loss(B) has been reached.
Each touched named unit was changed at most once and only to its
target slot. For a closest optimum B all named row changes must
have occurred: otherwise this procedure found an optimum differing
in strictly fewer named units (or strictly smaller positive cost).
The number of moves is therefore its Hamming distance, a lower
bound for every route to that B.

## Finding a closest optimum

In the slot graph, connect successive disjoint sibling pairs
within each row, leaving a singleton slot if the capacity is odd.
Connect each named unit to each eligible physical slot. A feasible
placement can be laid into its chosen slots so that the number of
empty sibling pairs is exactly the sum of floors of half the
row residuals: choose occupied slots leaving the desired number
of whole sibling pairs untouched. Thus the largest matching
among matchings saturating all units measures the optimal
number of unsplit doubles.

On the explicit slot graph, maximum-cardinality matching
with priority for saturating units and secondary weights for
assigning them to different rows finds a closest optimum.
Equivalently require saturation, maximize matching size, then
minimize move weight. With compressed very large row capacities
this is only an explicit-slot complexity statement.

## Replay

The replay computes the true shortest constrained route by
breadth-first search and compares it to minimum Hamming distance
to any optimum. It checks 52,224 feasible placements in 9,852
four-row two-slot boards with up to two eligible rows per unit,
and 28,154 feasible placements in 1,106 generated boards that
allow unequal capacities and larger choice sets.

```js
function check(cap,allow){
 const A=[], load=cap.map(()=>0), a=[];
 function gen(i){
  if(i===allow.length){A.push([a.join(""),load.reduce((s,z,j)=>s+((cap[j]-z)&1),0)/2]);return;}
  for(const j of allow[i])if(load[j]<cap[j]){
   a[i]=j;load[j]++;gen(i+1);load[j]--;
  }
 }
 gen(0);
 if(!A.length)return 0;
 const D=new Map(A), best=Math.min(...A.map(x=>x[1]));
 for(const L of new Set(A.map(x=>x[1]))){
  const Q=A.filter(x=>x[1]===best).map(x=>x[0]), dist=new Map(Q.map(x=>[x,0])); const targets=Q.slice();
  for(let z=0;z<Q.length;z++){
   const x=Q[z];
   for(let i=0;i<x.length;i++)for(const j of allow[i]){
    const y=x.slice(0,i)+j+x.slice(i+1);
    if(D.has(y)&&D.get(y)<=L+1&&!dist.has(y)){dist.set(y, dist.get(x)+1);Q.push(y);}
   }
  }
  for(const [x,v] of A)if(v===L){const d=Math.min(...targets.map(y=>[...x].filter((c,i)=>c!==y[i]).length));if(dist.get(x)!==d)throw Error(JSON.stringify({cap,allow,L,x,d,got:dist.get(x)}));}
 }
 return A.length;
}
const choices=[];
for(let i=0;i<4;i++){choices.push([i]);for(let j=i+1;j<4;j++)choices.push([i,j]);}
let b=0,n=0;
for(const a of choices)for(const c of choices)for(const d of choices)for(const e of choices){
 const z=check([2,2,2,2],[a,c,d,e]);if(z){b++;n+=z;}
}
let seed=101;
const rand=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>10)%m;};
let bb=0,nn=0;
for(let t=0;t<1500;t++){
 const cap=Array.from({length:4},()=>1+rand(4));
 const H=cap.reduce((x,y)=>x+y),B=rand(1+Math.floor(H/2)),U=H-2*B;
 if(U>8)continue;
 const z=check(cap,Array.from({length:U},()=>{const u=1+rand(15);return [0,1,2,3].filter(j=>(u>>j)&1);}));
 if(z){bb++;nn+=z;}
}
console.log(b,n,bb,nn);
```
