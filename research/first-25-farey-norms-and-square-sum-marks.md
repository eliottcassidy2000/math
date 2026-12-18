# The first 25: two square operations and the marks they need

The fractional labels and infinity in the Slack figure suggest reading projective rays; the colored integer labels are not assumed to be norms. This atlas uses the archived [Gaussian-square/Farey light-cone theorem](../01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md), [Ford/Ferrers companion](../05-knowledge/results/ford_farey_ferrers_harmonic_eleven_20261208.md), [24/25 atlas](../05-knowledge/results/twenty_four_twenty_five_signed_clocks_20261209/README.md), and [square-sum/Chan–Pak/graceful crosswalk](../05-knowledge/results/chanpak_graceful_ternary_20261115/GRACEFUL.md). The operational distinction is between a product test on primitive rays and a sum test on integer labels.

Let n=a²+b² on a primitive ray u=(a,b) and m=c²+d² on v=(c,d). Then nm=(u·v)²+det(u,v)². Farey adjacency means det=±1: on these **named** rays the signed dot product must have square nm−1. The mark is essential, even in the first 25: n=5 and m=13 give nm−1=64. Rays (1,2) and (2,3) touch (det −1, dot 8), but (1,2) and (3,2) do not (det −4, dot 7). Same norms, different result. This is a tiny exact example of the old matrix-gluing rule: compute the bilinear comparison before pooling labels.

## First-25 ledger

The last column lists neighbors within the finite square-sum graph. The Gaussian column lists primitive nonnegative coordinate pairs up to swap. Zeckendorf labels use Fibonacci parts 1,2,3,5,8,13,21.

| n | Prime factors | Zeckendorf parts | Primitive Gaussian pair | Square-sum neighbors |
|---:|---|---|---|---|
| 1 | 1 | 1 | 0,1 | 3, 8, 15, 24 |
| 2 | 2 | 2 | 1,1 | 7, 14, 23 |
| 3 | 3 | 3 | — | 1, 6, 13, 22 |
| 4 | 2·2 | 3+1 | — | 5, 12, 21 |
| 5 | 5 | 5 | 1,2 | 4, 11, 20 |
| 6 | 2·3 | 5+1 | — | 3, 10, 19 |
| 7 | 7 | 5+2 | — | 2, 9, 18 |
| 8 | 2·2·2 | 8 | — | 1, 17 |
| 9 | 3·3 | 8+1 | — | 7, 16 |
| 10 | 2·5 | 8+2 | 1,3 | 6, 15 |
| 11 | 11 | 8+3 | — | 5, 14, 25 |
| 12 | 2·2·3 | 8+3+1 | — | 4, 13, 24 |
| 13 | 13 | 13 | 2,3 | 3, 12, 23 |
| 14 | 2·7 | 13+1 | — | 2, 11, 22 |
| 15 | 3·5 | 13+2 | — | 1, 10, 21 |
| 16 | 2·2·2·2 | 13+3 | — | 9, 20 |
| 17 | 17 | 13+3+1 | 1,4 | 8, 19 |
| 18 | 2·3·3 | 13+5 | — | 7 |
| 19 | 19 | 13+5+1 | — | 6, 17 |
| 20 | 2·2·5 | 13+5+2 | — | 5, 16 |
| 21 | 3·7 | 21 | — | 4, 15 |
| 22 | 2·11 | 21+1 | — | 3, 14 |
| 23 | 23 | 21+2 | — | 2, 13 |
| 24 | 2·2·2·3 | 21+3 | — | 1, 12, 25 |
| 25 | 5·5 | 21+3+1 | 3,4 | 11, 24 |

The seven primitive norm classes are 1,2,5,10,13,17,25. Among distinct classes, the existential Farey gate has eleven links:
(1,2),(1,5),(1,10),(1,17),(2,5),(2,13),(2,25),(5,10),(5,13),(10,17),(13,25).
These are checked directly by the signed permutations of the listed pairs. The square-sum graph induced by the **same seven labels** has no links. In particular a Gaussian-square change of coordinates does not identify the two graphs.

## 24→25: a two-port splice recovers the actual spanning paths

In G24 the marked vertex 24 has only 1 and 12 as neighbors. Adding 25 introduces exactly the edges 24–25 and 25–11. In G25 every spanning path must start at the lone leaf 18. If 25 is an endpoint the chain is 18 ... 1/12–24–25; the direct path census below finds no such path. Otherwise 11–25–24 is forced, and 24 chooses port 1 or 12. The complete endpoint map is:

| 24's port | Other endpoint (besides 18) |
|---|---|
| 1 | 3, 8, 10, 23 |
| 12 | 2, 4, 9, 11, 13, 22 |

Each listed endpoint has one spanning path. The 4+6 split is therefore a marked cut of ten actual paths, not an identification with the ten merged tournament nodes. Mechanically this is the binary square-matrix seam: asking only for the number of endpoint classes forgets the compatible column (the selected port). For a spanning path whose endpoint is not inside the graft, one can contract the forced marked chain to an added (11,1) or (11,12) edge on the order-23 board. The resulting search must count only paths **using** the added labeled edge, not all paths in the augmented board. This converts a two-site insertion to a one-edge hit count. The 15,16,17 endpoints (8,9),(8,16),(16,17) show the complementary operation of endpoint extension rather than edge splicing.

```js
function census(n){const adj=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i!==j&&Number.isInteger(Math.sqrt(i+j+2)))); const E={};let path=[];const start={};function walk(u,seen){if(path.length===n){const a=path[0]+1,b=u+1;if(a<b){const k=a+','+b; (E[k]??=[]).push(path.map(x=>x+1));}return;}
for(const v of adj[u])if(!(seen&(1<<v))){path.push(v);walk(v,seen|1<<v);path.pop();}}
for(let u=0;u<n;u++){path=[u];walk(u,1<<u);}return E;}
const counts=Array.from({length:25},(_,i)=>Object.values(census(i+1)).flat().length);
if(counts.map((c,j)=>c?[j+1,c]:null).filter(Boolean).join(';')!=="15,1;16,1;17,1;23,3;25,10")throw Error("census");
const S={};
for(const p of Object.values(census(25)).flat()){
 const i=p.indexOf(25), j=p.indexOf(24);
 if(Math.abs(i-j)!==1 || p[2*i-j]!==11)throw Error("splice");
 const u=p[2*j-i],t=p[0]===18?p.at(-1):p[0];
 (S[u]??=[]).push(t);
}
if(JSON.stringify(S)!=='{"1":[3,8,10,23],"12":[2,4,9,11,13,22]}')throw Error("ports");
```
