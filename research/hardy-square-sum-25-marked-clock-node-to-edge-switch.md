# The 9–16 edge and the 24→25 square-sum repair form a marked Euler clock

Starting points: [the three paths on the first twelve nodes](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/micro_macro_descent_atlas_20261205/TWELVE-REPAIRS-FIFTEEN-DUADS-AND-TWO-PORT-SEAMS.md), [the odd-square bracket and 24→25 decoder](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/decoder_prime_square_20260925.md), [the Pythagorean port dictionary](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/research/gilbreath-knight-chart-pythagorean-square-sum-ports.md), and [Henriksson's local Euler denominator](https://hexagonmath.org/pdf/2612.03876v1), §3.

## Read the same numbers first as nodes, then as edges

On the first twelve labels, the three paths are
`2–7–9`, `12–4–5–11`, and `8–1–3–6–10`.
Their **vertex** counts are 3,4,5, and their **edge** counts are already different: 2,3,4. The path on 15 labels is the first spanning path; its two ends are 8 and 9. After that the useful mark is not the number on the arriving node but the edge it offers:

| arriving label | only backward edge | effect on the old spanning path |
|---|---|---|
| 16 | 9–16, sum 25 | extends the end at 9 |
| 17 | 8–17, sum 25 | extends the other end, at 8 |
| 18 | 7–18, sum 25 | hits the interior, so cannot extend; the only candidate using 36 is the forbidden loop 18–18 |

These statements use literal square reflections and the old uniqueness census. The first two repairs can be applied in either order because they touch opposite ends. No spanning path is created at 18: its new leaf has to be an endpoint, and deleting it would give a spanning path of Q17 ending at 7, whereas the only old path ends at 16 and 17.

This puts the paper's center 9/16 on a **named square-sum edge**, not just beside the three-squares formula. With root values (3,4,5), the edge labels are the two squared legs (9,16), and their sum is the squared hypotenuse. Its fellow edge 8–17 is the even-leg-to-hypotenuse port of the Euclid (m,n)=(4,1) triangle (15,8,17). In the same Euclid column, changing n to 3 gives (7,24,25) and the edge 24–25 at sum 49. The smaller (2,1) column gives (3,4,5) and edge 4–5 at sum 9. All three triangle ports use the same operation: 2mn+(m²+n²)=(m+n)². The exceptional attachment at 18 is different: a square reflection lands on the diagonal.

## A literal 25-state switch, with the missing edges named

Every spanning path of Q25 must use 11–25–24. Both incidences are real square-sum edges, at sums 36 and 49. Direct the path from the endpoint 18, close it with a *marked* arc from its other endpoint back to 18, and put the Euler switch at 25. Denote the predecessor and successor of 25 by u,v, so {u,v}={11,24}. Replace the two-column transition (u→25→v) by
`e_u ↦ a e_25 − t e_v` and `e_25 ↦ t e_25 + a e_v`, where a²+t²=1 and a≥0; leave every other transition unchanged.

The resulting matrix is the [orthogonal local Euler clock](https://github.com/eliottcassidy2000/math/blob/50ef343eabcf07fde093d9103a2f683ee091519b/research/hardy-henriksson-degree-25-orthogonal-clock-and-number-index.md), now on the *actual square-sum path order*. The only new off-path transition at the switch, the bypass (u→v), is exactly the virtual **11–24 edge** of the old suppression proof. At t=−1 the path clock reduces to the negative singleton at 25 plus the closed 24-state cycle built from the suppressed path. This realizes the paper's ((1+X)(1−X^{24})) as the same two operations on the archived marked graph. The virtual bypass is mandatory because 11+24=35; the return arc is also mandatory and distinct, since 18 has only neighbor 7 in Q25 and that neighbor is already next on every path. The deliberate loop at the switch is an internal tap, not a square-sum edge.

One can mark the return arc with arbitrary weight w. Expansion by directed cycles gives the exact polynomial `1−tX−wX^24(X−t)`: the loop gives −tX; the bypass cycle gives +wtX^24, and the full 25-cycle together with the disjoint loop-plus-bypass contribution gives −wX^25 since a²+t²=1. In particular deleting the return arc, even if one keeps the local bypass, gives exactly the one-tap polynomial 1−tX. The missing late coefficients are literally a missing return, not lost vertex labels. Only w=1 is needed for the paper's orthogonal realization.

The ten archived Hamilton paths have distinct remaining endpoints 2,3,4,8,9,10,11,13,22,23. In all ten cases the same bypass is forced, while the marked closure moves. This is a named attachment example of the distinction in the tournament archive between reading a local mark and observing the full return.

## The historical {2,3,11} is a bracket test

The intended historical statistic is not an aliquot congruence. It asks whether a prime p and a nontrivial multiple can fit in the *same* consecutive odd-square bracket. The archived formula is 2p≤(2m+1)² for p in the bracket ((2m−1)²,(2m+1)²]. In the first two brackets the successful integer labels are 2,3,4 and 10,11,12. The next bracket already fails at its smallest candidate since 2·26−49=3; the gap only grows thereafter. The prime set is exactly {2,3,11}, even with a strict upper bound. As a second test, among those prime doubling witnesses only 3–6 is itself a square-sum edge: 2p+p=3p is a square exactly at p=3. Thus the doubling witness for 11 supplies 22 *within the same bracket*; the Q25 clock uses 11 as an internal contact and, on the archived explicit path, 22 as the closing endpoint. These are distinct roles of the same marked labels. The other natural candidate, the closed square 25, is a vertex cutoff but its compulsory incoming edges use 36 and 49, not sum 25.

This is a finite graph realization of the local denominator and its switched returns. It neither supplies the prime-window estimates nor turns the reported full-Selberg result into a statement about Dirichlet GRH.

```javascript
const sq=n=>Number.isInteger(Math.sqrt(n))
function graph(n){return Array.from({length:n+1},(_,i)=>i?Array.from({length:n},(_,j)=>j+1).filter(j=>j!==i&&sq(i+j)):[])}
function paths(n,start){
 const g=graph(n),P=[],out=[]
 function dfs(i,m){
  P.push(i);m|=1<<(i-1)
  if(P.length===n)out.push(P.slice())
  else for(const j of g[i])if(!(m&(1<<(j-1))))dfs(j,m)
  P.pop()
 }
 dfs(start,0);return out
}
const Q=graph(12),seen=new Set(),components=[]
for(let i=1;i<=12;i++)if(!seen.has(i)){const A=[i];seen.add(i);for(const x of A)for(const y of Q[x])if(!seen.has(y)){seen.add(y);A.push(y)}components.push(A.length)}
if(components.join()!=='5,3,4')throw Error(components)
const R=[[15,8],[16,8],[17,17],[18,18],[24,18],[25,18]].map(([n,s])=>[n,paths(n,s)])
if(R.map(x=>x[1].length).join()!=='1,1,1,0,0,10')throw Error(R.map(x=>x[1].length))
const hist={}
for(const h of R.at(-1)[1]) {
 const i=h.indexOf(25), q=h.at(-1)
 if([h[i-1],h[i+1]].sort((a,b)=>a-b).join()!=='11,24'||sq(18+q)||sq(11+24))throw Error(h)
 hist[q]=(hist[q]??0)+1
}
return {components,pathCounts:R.map(x=>[x[0],x[1].length]),closureEndpoints:hist}
```
