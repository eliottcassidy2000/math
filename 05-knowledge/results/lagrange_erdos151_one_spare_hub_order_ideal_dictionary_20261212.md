# One-spare DAG hubs are an order-ideal repair model

[Nemenyi's directed hub theorem](nemenyi_erdos151_hub_detours_directed_pathwidth_20261212.md) gives exact peak cost, from one spare on DAGs to n on a bidirected complete dependency graph. At the one-spare end there is a separate counting theorem: **all shortest optimal full repairs are exactly the linear extensions of the dependency poset**. The one-spare decision is simple on this family, but counting such schedules is #P-complete, by the count-preserving reduction from [Brightwell and Winkler's linear-extension problem](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/BrightwellGraham/brightwelllinext.pdf). The complexity claim is under the usual counting reductions of that result, and concerns the specified hub construction, not Erdős #151 itself.

## Spokes are ideals and every shortest repair has a word

Use the hub z, left and right spokes at label i, and a base edge a_i b_j for each dependency j→i plus the diagonals. The graph is K4-free. Its n edge-disjoint diagonal triangles force at least n reds. With all base edges blue, a minimum palette chooses one spoke per label; mark i as new for the right spoke. The dependency triangle says either i is old or j is new. Thus the new set is an ideal of the reachability poset P.

Between spoke-ideal minima I and J, the Hamming distance is 2|I△J|. Every shortest repair attaining that distance flips each difference edge once, never uses another edge, and under a one-spare budget must alternate one addition with one deletion. The old red it deletes must be the other spoke of that same label: otherwise an edge-disjoint diagonal triangle would go uncovered. Hence a schedule is exactly a legal sequence of single-label ideal toggles, with the addition before deletion at each toggle. Such a sequence exists: remove I\J in reverse poset order then add J\I in poset order. The count is

    binom(|I△J|, |I\J|) · e(P restricted to I\J) · e(P restricted to J\I),

where e counts linear extensions and the first extension is read backwards. Elements in opposite difference sets are incomparable because I,J are ideals; their two orders can therefore be shuffled freely. This proves the full count when I is empty and J is all labels and gives the reduction for arbitrary posets. Counting is in #P: a length-2n candidate edge sequence can be checked directly. Six successive two-element antichains give exactly 64 one-spare schedules, for a completely different reason than the two disjoint four-cycles in the closed-thin count.

## All minimum palettes, including red diagonals

At size n every diagonal triangle must contain exactly one red and no off-diagonal edge can be red. So each label is old, new, or neutral (diagonal red). The dependency clauses still say that j is new or i is old. If the new set is I, it must be an ideal, and the neutral set is any subset of the minimal elements of P\I. For necessity follow a path into a neutral label backwards: every predecessor is forced new. Conversely no dependency can enter a new label from outside I or enter a neutral label from outside I, and arcs into old labels are already satisfied. Thus the total minimum-palette count is Σ_(I ideal) 2^|min(P\I)|. In interval language, these are exactly the pairs [I,I∪Z] with Z such a subset.

## Archive connection: exact conditional order laws

The September [Collatz crossroads poset study](crossroads_poset_20260926_width.md) separates an induced poset from the restriction of a *uniform full extension*. The same distinction transfers literally to minimum-budget schedules under the bijection: for just a<c and b isolated, a precedes b in two of the three full schedules, not half. Keeping only the two toggled labels would falsely predict independence. This reuses the elementary archived insertion law, not any claim about Collatz convergence or the Kahn–Saks manuscript.

## Replay

Compare direct minimum-palette and physical one-spare enumerations with the two formulas on all 1,099 edge subsets consistent with a fixed vertex order of size at most five. The order suffices to represent all DAG isomorphism types at those sizes; no quotient is used in the code.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
let dags=0,states=0,ends=0,steps=0;
for(let n=1;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const K=(1<<n)-1, math=[];
 for(let m=0;m<1<<E.length;m++){
  const D=E.filter((_,i)=>m>>i&1),pred=Array(n).fill(0); for(const [i,j] of D)pred[j]|=1<<i;
  const ideals=[];for(let S=0;S<=K;S++)if(pred.every((x,i)=>!(S>>i&1)||(x&S)===x))ideals.push(S);
  let face=0;for(const S of ideals)face+=2**pred.filter((x,i)=>!(S>>i&1)&&(x&S)===x).length;
  let exact=0;for(let s=0;s<3**n;s++){
   const a=Array.from({length:n},(_,i)=>Math.floor(s/3**i)%3);
   if(D.every(([j,i])=>a[i]===0||a[j]===1))exact++;
   states++;
  }
  if(exact!==face)throw Error("face count");
  const top=new Float64Array(1<<n);top[0]=1;
  for(const S of ideals)for(let i=0;i<n;i++)if(!(S>>i&1)&&(S&pred[i])===pred[i])top[S|1<<i]+=top[S];
  const A=new Float64Array(1<<(2*n));A[K]=1;
  for(let r=0;r<1<<n;r++)for(let l=K;l>=0;l--){
   const k=l+r*(1<<n),q=A[k];if(!q)continue;
   for(let i=0;i<n;i++){
    const t=1<<i;
    if(!(r&t)&&pc(l)+pc(r)<n+1){A[k+(1<<n)*t]+=q;steps++;}
    if((l&t)&&(r&t)&&D.every(([j,v])=>v!==i||r>>j&1)){A[k-t]+=q;steps++;}
   }
  }
  if(A[K<<n]!==top[K])throw Error("schedule count");
  ends+=A[K<<n];dags++;
 }
}
console.log({dags,states,ends,steps});
```
