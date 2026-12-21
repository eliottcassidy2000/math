# Hasse's bound prevents two simultaneous first topological defects in a Paley tournament

Use the [one-sided guard topology](https://github.com/eliottcassidy2000/abstract-structures/blob/ab6c700142d1782a500a70a3782e4b7bfc752cc1/abstract-concepts/riesel-guard-coverage-one-sided-topology-and-towers.md): generate opens by the full family of out-neighborhoods. The signature of a vertex is its in-neighborhood. These are all distinct in any tournament, and the specialization order is signature inclusion. Call (a,b) a comparison if In(a) is properly contained in In(b). Equivalently a→b and no directed triangle contains a→b. Indeed a witness to non-inclusion when a→b is precisely b→z→a.

Let q=4t+3 be a prime power and start with the Paley tournament. The topology is discrete and the fewest arc reversals making it nondiscrete is **t+1=(q+1)/4**. For every q≥11, every edit at this distance that changes the topology makes exactly **one** strict comparison. Consequently there are **3·binom(q,2)·2^t** distinct minimum edits, each gives 3·2^(q−2) opens, and the resulting homeomorphism group is S_(q−2), rather than S_q. Here these are homeomorphisms of the topology, not necessarily tournament automorphisms.

## Minimum edit at one named comparison

In a doubly regular tournament each pair has t common out-neighbors and t common in-neighbors, and each vertex has outdegree 2t+1. For the existing arc a→b there are t+1 two-step paths b→z→a and t two-step paths a→z→b: decompose either out-neighborhood into the common out-neighbors, the other endpoint if present, and the remaining witnesses. To keep the arc while making a comparison needs one flip on each of its t+1 witness paths. They are edge-disjoint, so equality means exactly one choice per path. To reverse the arc and compare the other way one must flip the arc itself and one edge per t old paths in its direction. The minimal cost is the same. No extra edge can appear in a minimum edit. This proves the distance and gives 2^(t+1)+2^t edits per original unordered pair, counted with multiplicity if two comparisons occur.

## Why equality cannot create two comparisons for q≥19

The edit support for a comparison is incident to its pair of endpoints. For disjoint endpoint pairs the common support has at most four edges, fewer than t+1. Oppositely directed comparisons at a shared endpoint a cannot share an external edge a–z: one requires z→a in the original and the other requires a→z. Their common support is then confined to the three marked edges.

For two comparisons a→b and a→c, any shared external flip a–z needs z→a and both b→z and c→z. There are at most t minus the number of common out-neighbors of a,b,c. Of the three marked edges at most one can be used in both repairs: a–b is shared only if b→a and c→b originally, a–c only if c→a and b→c, and b–c cannot be a witness edge for both (it would require both directions). The case of two comparisons pointing toward a is the converse argument, using common in-neighbors.

The obstruction is therefore a genuine triple intersection. Put P(x)=(x−a)(x−b)(x−c) and let τ be the trace of y²=P(x). If ε=1 for a transitive triple and zero for a cyclic triple, character expansion gives
```
8·|common out| = q−3−4ε−τ,
8·|common in|  = q−3−4ε+τ.
```
For the first formula, sum the product of the three terms 1+χ(x−a) over the field. Single character sums vanish, each of the three pair sums is −1, and the cubic sum is −τ. Removing the marked roots subtracts 4 for the unique sink if there is one; the other roots contribute zero. The second formula uses minus signs and removes the source instead. By [Hasse's theorem](https://math.mit.edu/classes/18.783/2021/LectureNotes7.pdf), both counts are at least (q−7−2√q)/8>0 for q≥19. Thus same-direction comparisons also cannot share t+1 flips. The first loss of discreteness is a single comparison. Its two endpoints are fixed by every homeomorphism, and the other q−2 points are indistinguishable as isolated elements of the order.

## Small exact cases and replay

For the prime powers below 19, q≡3 mod 4 gives only 3, 7, 11. At 11 the same single-comparison conclusion holds by enumerating minimum edit sets. At 7 there are 42 edit sets with one strict comparison and 42 with two. At 3 each of the three possible first edits creates a chain of three strict comparisons. The enumeration independently matches the formula through 31.

```js
for(const p of [3,7,11,19,23,31]){
 const sq=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)*(i+1)%p));
 const arc=(a,b)=>sq.has((b-a+p)%p), key=(a,b)=>Math.min(a,b)*p+Math.max(a,b);
 const bins=new Map();
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(a!==b){
  const w=[];
  for(let c=0;c<p;c++)if(c!==a&&c!==b&&arc(b,c)&&arc(c,a))w.push([key(b,c),key(c,a)]);
  const start=arc(a,b)?[]:[key(a,b)];if(start.length+w.length!==(p+1)/4)throw Error(p);
  for(let m=0;m<(1<<w.length);m++){
   const k=start.concat(w.map((x,i)=>x[(m>>i)&1])).sort((a,b)=>a-b).join(',');
   bins.set(k,(bins.get(k)||0)+1);
  }
 }
 const hist={};for(const v of bins.values())hist[v]=(hist[v]||0)+1;
 console.log(p,hist);
}
```

The radius alone follows from double regularity. Uniqueness at that radius uses the marked triple count, the same information carried by the [Paley elliptic Euler-factor dictionary](https://github.com/eliottcassidy2000/math/blob/a7cbc2edffa1a42d3088add2020b4c6ea699dea3/research/littlewood-paley-elliptic-euler-factor-and-drt-hasse-obstruction.md), not the unmarked discrete topology. This does not infer an elliptic rank or identify the tournament with its automorphism tower.