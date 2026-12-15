# Exact mean quotient costs in the 1155 terminal-band wheel

Strengthen the [strict four-prime slack certificate](gilbreath-terminal-band-eleven-wheel-strict-slack.md). Suppose consecutive actual primes above 11 have a band of L half-gaps g_j = 1+Mt_j with M=2^k and t_j≥0. Then **uniformly in k**
`Σ t_j ≥ (32/31)L − 141.`
The 32/31 is the best uniform slope in this *wheel automaton*, attained at k≡6 mod 60. In each individual phase the exact wheel slope is as follows, indexed by k modulo 60:
```
0..9: 45/32  141/103  236/211  4/3  2/1  16/13  32/31  3/1  3/2  41/29
10..19: 71/61  4/3  7/5  118/79  2/1  4/3  244/191  29/17  48/43  71/47
20..29: 3/2  4/3  67/62  69/53  2/1  62/51  127/122  4/3  3/2  31/23
30..39: 118/113  4/3  3/2  26/23  2/1  197/164  26/19  79/52  3/2  4/3
40..49: 94/71  16/13  34/29  5/4  2/1  72/61  31/29  41/32  3/2  37/31
50..59: 17/16  4/3  251/184  16/13  2/1  172/139  3/2  31/25  247/227  31/23
```
For the four mod-15 groups, their uniform slopes are 244/191, 26/23, 32/31, and 197/164, respectively for M≡1,2,4,8. The previous four-prime proof only paid one slack unit after a maximal tight run in the old wheel; the new potentials price the full recurring slack, and give a larger lower bound even in its worst phase. These are necessary arithmetic costs, not sufficient conditions for consecutive primes or for a first wall failure.

## Why the finite certificates are exact

Write W=1155 and let U be its 480 unit states. At fixed M, the least quotient on a transition u→v is the unique c∈[0,W−1] with v=u+2(1+Mc) mod W. A larger actual quotient only increases cost. For a proposed mean p/q, a potential h satisfying
`q c ≥ p+h(v)−h(u)`
on **every** wheel edge gives the lower bound after telescoping, with additive loss at most (max h−min h)/q. A directed cycle of equalities proves sharpness. The candidates below are obtained by [Karp's minimum-mean-cycle recurrence](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1977/Archive/ERL-m-77-47.pdf#page=3) on a sparse candidate subgraph with c≤15. The certificate does **not** assume that pruning leaves the true optimum: it computes a potential, checks all possible edges that could violate it in the full graph (quotients past p/q + range(h)/q are automatically safe), then tests that the full tight graph has a directed cycle. Thus the full wheel is verified independently of the candidate generator.

In the long-band short-interval-PNT regime described in [the earlier terminal collar](https://github.com/eliottcassidy2000/each-problem/blob/2e52a07e74ece44f67c7c436ca86e615ff5ed6de/gilbreath/mersenne-two-unit-terminal-band-fifteen-wheel.md), where the average half-gap is (1/2+o(1))log p_end, this makes the ceiling on M at most (31/64+o(1))log p_end uniformly, instead of the earlier worst-phase (4/7+o(1))log p_end from the 15-wheel. This is a consequence under the same long-band regime, not a claim that such bands must exist or that the resulting ceiling rules them out.

The concurrent [junction-tree criterion](https://github.com/eliottcassidy2000/math/blob/e6fd6486556f7c5eabdd4702b2f2523c50f33e6c/research/bott-many-batch-partitions-junction-tree-census.md) uses equality of an additive score to enforce every block constraint. Here the analogous useful move is to retain **all** zero-slack edges rather than total counts: an exact minimum requires a cycle in the simultaneous tight constraints, while an acyclic equality graph rules out even indefinitely repeating the cheapest cost. A tree feasibility witness and a cyclic mean witness are not interchangeable.

## Replay

```js
function certificate(){
const W=1155;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const U=Array.from({length:W},(_,i)=>i).filter(u=>gcd(u,W)===1), I=new Map(U.map((u,i)=>[u,i])), n=U.length;
let M=1;const rows=[];
for(let k=0;!k||M!==1;k++,M=2*M%W){
 const E=U.flatMap((u,i)=>Array.from({length:16},(_,c)=>[i,I.get((u+2*(1+M*c))%W),c]).filter(e=>e[1]!==undefined));
 const D=[new Int32Array(n)];
 for(let j=1;j<=n;j++){
  const h=new Int32Array(n).fill(1e8),g=D[j-1];
  for(const [u,v,c] of E)if(g[u]+c<h[v])h[v]=g[u]+c;
  D.push(h);
 }
 let p=1e8,q=1;
 for(let v=0;v<n;v++){
  if(D[n][v]>=1e8)continue;
  let a=-1e8,b=1;
  for(let j=0;j<n;j++){const d=D[n][v]-D[j][v],l=n-j;if(D[j][v]<1e8&&d*b>a*l){a=d;b=l;}}
  if(a*q<p*b){p=a;q=b;}
 }
 const G=gcd(p,q);p/=G;q/=G;
 const h=new Int32Array(n);
 for(let j=0;j<n;j++){
  let changed=false;
  for(const [u,v,c] of E){const b=h[u]+q*c-p;if(b<h[v]){h[v]=b;changed=true;}}
  if(!changed)break;
 }
 const zero=U.map(()=>[]), indeg=new Int32Array(n), range=Math.max(...h)-Math.min(...h);
 for(let u=0;u<n;u++){
  for(let c=0;c<W;c++){
    if(q*c>p+range)break;
    const v=I.get((U[u]+2*(1+M*c))%W);if(v===undefined)continue;
    const w=q*c-p+h[u]-h[v];
    if(w<0)throw Error("invalid potential at "+k+","+c);
    if(w===0){zero[u].push(v);indeg[v]++;}
  }
 }
 const a=[];for(let u=0;u<n;u++)if(!indeg[u])a.push(u);
 for(let i=0;i<a.length;i++)for(const v of zero[a[i]])if(--indeg[v]===0)a.push(v);
 if(a.length===n)throw Error("no tight witness cycle at "+k);
 rows.push([k,M,p,q,range]);
}
return rows;
}
const expected=["45/32","141/103","236/211","4/3","2/1","16/13","32/31","3/1","3/2","41/29","71/61","4/3","7/5","118/79","2/1","4/3","244/191","29/17","48/43","71/47","3/2","4/3","67/62","69/53","2/1","62/51","127/122","4/3","3/2","31/23","118/113","4/3","3/2","26/23","2/1","197/164","26/19","79/52","3/2","4/3","94/71","16/13","34/29","5/4","2/1","72/61","31/29","41/32","3/2","37/31","17/16","4/3","251/184","16/13","2/1","172/139","3/2","31/25","247/227","31/23"];
const rows=certificate();
if(rows.length!==60)throw Error("phase count");
for(const [k,M,p,q,R] of rows) {
 if(p+"/"+q!==expected[k])throw Error("slope "+k);
 if(31*p<32*q||R>141*q)throw Error("uniform constants "+k);
}
```

## Joint charges at the weakest span phase, and the scope correction

The [archived reverse-Lucas proof](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure) already excludes the anchored odd two-unit route, without a cap. These wheel results apply to **unanchored** congruent bands, or to a sub-band in another route only once its congruence has actually been proved. They are not progress on an already-closed first-failure route. The [independent full mean table](https://github.com/eliottcassidy2000/math/blob/2490e2552838a188fb6f95dc11b0f754c9e169d4/research/weil-gilbreath-eleven-wheel-exact-terminal-toll-spectrum.md) uses a common scaled normalization for a smaller uniform finite loss.

The weighted method additionally certifies costs not covered by a single greedy minimum-span trajectory. At k≡6 mod 60, define H_s as the number of quotients c≥s in the band. Replacing c by c+b[c≥s] gives the following **sharp wheel mean slopes** (additive loss by the potential range divided by the denominator). The rows also certify that the two charges cannot be optimized independently.

| b | s | exact mean | scaled potential range | tight witness (length, quotient sum, H_s) |
|---:|---:|---:|---:|---|
| 1 | 2 | 194/155 | 1950 | (155, 160, 34) |
| 2 | 2 | 228/155 | 2410 | (155, 160, 34) |
| 4 | 2 | 296/155 | 3330 | (155, 160, 34) |
| 1 | 3 | 164/155 | 1690 | (155, 160, 4) |

In particular, q=155, p=194 for c+[c≥2], strictly above the sum of the separate minima 32/31 + 1/7. A pure span certificate does not determine heavy-gap frequency. The earlier mod-15 heavy-lane lift gave a valid lower bound; this independent weighted test prices their joint use. Reproduction: for M=64 replace the linear weight q*c by q*(c+b*Number(c>=s)) throughout the candidate, potential and full-verifier passes. For a witness, find a directed back-edge in the tight graph and sum its cycle's raw quotients. Replay used c≤15 for the candidate generator; full validation still controls every omitted edge.
