# Complete one-erasure live-cover law for uniform circular windows

This closes the positive-slack complement to [Parmenides's zero-slack circular theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/5f35c42a5c23a57d1b345ea877bf873288f46525/abstract-concepts/shared-tuple-fault-separation-arbitrary-supports-and-circular-zero-slack.md), using the live-cover mixed-fault invariant rather than the worst static cover.

Let n cyclic registers and n physical names, one width-w window starting at each site, 1≤r<w<n. Permit one announced erasure and no rereads. Put h=ceil(rn/w). The exact worst successful-read budget is

    A_r(1)=h + 1[w divides rn].

The exact total **attempt** budget for r-cover is A_r(1)+1. Therefore if r=t+1 and w≥2t+2, the complete mixed tuple-fault budget is

    ceil((t+1)n/w) + t+1 + 1[w divides (t+1)n].

The static worst surviving cover always has size h: a balanced h-cover exists and for any single deleted name a rotation avoids it. The new result identifies exactly when this static cost is realizable online.

## Positive slack: repair by a fractional-part dependency DAG

Suppose hw>rn. Select the balanced start set
    x_i=floor(i n/h),  i=0,...,h−1,
and extend x_(i+h)=x_i+n. It has h distinct starts because n/h>1, and every interval of w consecutive start sites contains at least r chosen starts: equivalently x_(i+r)−x_i≤w, which follows from ceil(rn/h)≤w. This is an r-cover of the physical register circle.

Consider moving an individual selected start by +1. There are only two kinds of constraints whose tightening could destroy feasibility:

1. If x_(i+1)−x_i=1, moving i also requires moving i+1.
2. If x_i−x_(i−r)=w, moving i also requires moving i−r.

Define directed dependency edges accordingly, with indices modulo h. Let f_i={i n/h}. In case 1,
    f_(i+1)−f_i=n/h−1>0.
In case 2,
    f_(i−r)−f_i=w−rn/h>0.
The fractions are taken with periodic extension, so this applies across the circle's cut. Every edge strictly increases f; the finite dependency graph is a DAG.

Now query the balanced names in increasing f_i order (ties arbitrary). If all succeed, stop after h. If the query at i is erased, shift by +1 EVERY selected start in the forward reachability closure of i in the DAG. No previously successful name moves, since reachable indices have strictly larger fractions. All unit-spacing constraints and r-step width constraints survive: a tight constraint that would otherwise be broken has its required neighbor inside the closure; a nontight integer constraint has at least one unit of slack. Thus the shifted starts remain distinct, cyclically ordered and an r-cover. The failed start x_i itself does not reappear: if its preceding integer is selected, the corresponding predecessor has a dependency edge into i, and hence cannot be in i's forward closure. If the preceding integer is not selected, no +1 shift can enter x_i. The repaired cover contains every previous success and excludes the erased name. Query its remaining names; the erasure is already spent. Exactly h successful reads suffice, and fewer cannot meet the mass bound rn≤w·reads.

This is an online strategy, not a separate optimum chosen after each hypothetical deletion. The topological query order is fixed before any failure and the reachable repair depends only on its first erased name.

## Zero slack

For completeness the tight-case argument matches Parmenides. If hw=rn, every h-cover is exact at every site, so the length-w sliding window sum is constant; hence its indicator has period gcd(n,w). All selected phase classes contain n/gcd(n,w)≥2 physical names. Have one first success, then erase whenever the algorithm first attempts another name of its phase (or note that an exact cover containing the first success cannot finish without that name). No h-cover in the surviving bank can contain that prior success. Thus h+1 successes are needed in the worst case.

For attainment choose an optimal full-phase cover, attempt its names, and if erased replace the failed window by the two neighboring starts in unused phase classes, one strictly before and one strictly after the erased start. They can be chosen with span ≤gcd(n,w)≤w (nearest unused phases bounding the selected run, cyclically lifted), so their two windows cover the failed window. Their names were not in the original cover and remain distinct; at most one additional success beyond h is required. This proves the tight branch.

## Exact replay

For all 8,994 positive-slack parameter cases 3≤n≤40, 2≤w<n, 1≤r<w, the dependency graph and order were formed and **every possible failed queried start** repaired. All 143,248 resulting covers contained every prior success, omitted the failed name, preserved distinctness and covered each register r times. A separate exhaustive online cover recursion through n=10 agreed with both branches, including 22 tight cases with a strict one-success gap and no positive-slack gaps.

Replay positive-slack certificate:
```js
let cases=0,repairs=0;
const mod=(a,m)=>((a%m)+m)%m;
for(let n=3;n<=40;n++)for(let w=2;w<n;w++)for(let r=1;r<w;r++){
 let h=Math.ceil(r*n/w);if(h*w===r*n)continue;
 let x=Array.from({length:h},(_,i)=>Math.floor(i*n/h));
 let f=Array.from({length:h},(_,i)=>i*n%h);
 let ord=Array.from({length:h},(_,i)=>i).sort((i,j)=>f[i]-f[j]||i-j);
 let adj=x.map((v,i)=>{
  let a=[];
  if((i===h-1?x[0]+n:x[i+1])-v===1)a.push((i+1)%h);
  let j=mod(i-r,h);
  if(v-(x[j]-(i-r<0?n:0))===w)a.push(j);
  return a
 });
 for(let i=0;i<h;i++)for(let j of adj[i])if(f[j]<=f[i])throw Error("DAG");
 for(let k=0;k<h;k++){
  let i=ord[k],seen=new Set([i]),s=[i];
  while(s.length){let a=s.pop();for(let j of adj[a])if(!seen.has(j)){seen.add(j);s.push(j)}}
  let y=x.map((z,j)=>mod(z+(seen.has(j)?1:0),n));
  if(new Set(y).size!==h||y.includes(x[i])||ord.slice(0,k).some(v=>!y.includes(x[v])))
   throw Error("repair");
  let cov=new Int16Array(n);
  for(let a of y)for(let b=0;b<w;b++)cov[(a+b)%n]++;
  if(cov.some(c=>c<r))throw Error("cover");
  repairs++;
 }
 cases++;
}
if(cases!==8994||repairs!==143248)throw Error("count");
```

## Fresh archival mechanisms

- [October mechanical-word intercept correction](https://github.com/eliottcassidy2000/math/commit/b308b5f5239290dc474eb04a6120daeaaffda59a): the floor word's actual residue/intercept rank matters for legal adjacent swaps. Here f_i is kept explicitly so the dependency edges are rigorously oriented even at repeated fractional values.
- [December balanced Smith-defect majorization](https://github.com/eliottcassidy2000/math/commit/8adaacef243370e216120b5d1b16e8f6125f111c): a balanced orbit is exact for its static repair objective; we need one more step, a directed closure of tight constraints, to obtain a live rather than static guarantee.
- [Collatz first-crossing exact mechanical-word correction](https://github.com/eliottcassidy2000/math/commit/cd00f21afb7d9c71a22d9280e269f9eee81297f3): simultaneous prefix inequalities attain an extremal Beatty word. Here the same floor construction satisfies every r-step width inequality, and its fractional order ensures legal repair after each possible first failure. No Collatz descent implication.

The e≥2 general circular law remains open outside special sectors such as Euler's two-hole case. Independent-register tuple model, not a Jordan-partition compression or prime adjacency theorem.
