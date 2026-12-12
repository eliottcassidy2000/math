# Tournament palette repair: nested cuts, Paley budgets, and a seven-label obstruction

**Scope.** A theorem for the directed-hub palette model in [Nemenyi's note](https://github.com/eliottcassidy2000/math/blob/e38ef928b0b693c9688d0a870f1978dd022e45b9/05-knowledge/results/nemenyi_erdos151_hub_detours_directed_pathwidth_20261212.md). The underlying hosts are K4-free; this is not a solution of Erdős #151. The hub theorem identifies the least spare-red budget between the all-left and all-right minimum palettes with one plus directed pathwidth, allowing arbitrary detours. Here we compute and bound that quantity through tournament adjacency.

## An exact suffix test

Use the incoming-prefix boundary convention. If P is the processed prefix and R its complement, a vertex in P is inactive precisely when no vertex of R beats it. For a tournament that means it beats every vertex of R. Let C(R) be the set of common beaters, C(empty)=V. The boundary is therefore n−|R|−|C(R)|. If using the other orientation convention, transpose the matrix. Transposing a digraph preserves directed pathwidth, by reversing a directed path decomposition.

Consequently the deficit d=n−directed pathwidth is the largest integer D admitting a chain R_1 ⊂ ... ⊂ R_D, |R_r|=r, such that |C(R_r)|≥D−r for every r≤D. After size D the bounds are automatic, and a chain specifies the last D entries in reverse order. The matrix implementation simply intersects columns, C(R+v)=C(R)∩C({v}). There is no need to store the order by which R was reached: identical surviving R have identical future tests. The Paley translations let us fix R_1={0}.

## A single best cut at each scale does not suffice

For clarity describe the out-neighborhood form of the same test (transpose the example to use incoming neighbors). Number vertices 0 through 6. Out-neighbor sets, as little-endian bit masks, are (62,92,104,112,100,66,1). The individually best values of r+|C(R)| for r=1 through 7 are (6,5,5,5,6,6,7). But D=5 fails: the only admissible pair is {0,1}, with common successors {2,3,4}; the only admissible triple is {2,3,4}, with common successors {5,6}. They cannot nest. D=4 succeeds via 0,1,2,3. The true spare budget is 4, not the independently optimized 3. Exhaustive checks of all 33,864 labeled tournaments of orders 3–6 found no smaller order with this discrepancy. The seven-label obstruction itself is proved by the explicit pair/triple lists, independently of the search.

## An all-orders Paley bound

For q≡3 mod 4 a prime power, take x→y iff y−x is a nonzero square in F_q. Its skew matrix S has entries chi(y−x), diagonal zero, and satisfies S1=0 and SS^T=qI−J. Indeed, the diagonal correlation is q−1 and for distinct x,y the off-diagonal sum equals −1: the ratio (z−x)/(z−y), with z≠y, ranges over the field minus 1, and the quadratic characters of this ratio and the product agree.

Any homogeneous directed rectangle A→B, of sizes a,b>0, has 1_A^T S 1_B=ab. Center both indicators, use the norm sqrt(q) on the mean-zero space, and square to obtain
```
(q−1)ab + q(a+b) ≤ q².
```
The chain at r=floor(d/2) gives such a rectangle, taking b=r and a exactly ceil(d/2) among its common beaters. Thus
```
(q−1) floor(d²/4) + qd ≤ q².
```
In particular Paley hub palettes eventually need q−O(sqrt(q)) spare reds, compared with the bidirected cost q and the transitive cost 1 on the same unoriented complete label graph. The inequality is necessary, not sufficient. The seven-label example explains the missing nestedness in using per-cut tests alone.

## Exact replay

The suffix chain can stop at size r and certify r; any extension is capped by r+|C(R)|. Thus the best continuation from R obeys F(R)=max(r, min(r+|C(R)|, max_v F(R+v))) with F(V)=n. Call it at {0}; branches stop as soon as their cap has been attained. Suffix order is from the very last addition backwards.

| q | deficit | width | spare reds | suffix from the end |
|---:|---:|---:|---:|---|
| 3 | 2 | 1 | 2 | 0, 1 |
| 7 | 3 | 4 | 5 | 0, 1, 2 |
| 11 | 4 | 7 | 8 | 0, 1, 2, 3 |
| 19 | 6 | 13 | 14 | 0, 1, 12, 2, 3, 4 |
| 23 | 6 | 17 | 18 | 0, 1, 4, 6, 2, 3 |
| 27 | 7 | 20 | 21 | 0, 1, 10, 13, 2, 7, 3 |
| 31 | 7 | 24 | 25 | 0, 1, 6, 17, 8, 2, 3 |
| 43 | 8 | 35 | 36 | 0, 1, 2, 8, 12, 4, 3, 5 |
| 47 | 8 | 39 | 40 | 0, 1, 2, 5, 7, 6, 3, 4 |

The q=11 case is literally a 23-vertex hub host; q=23 here refers instead to the number of labels (47 host vertices). Padding the 23-vertex host by one or two pendant leaves gives hosts of orders 24 and 25 with the same exact budget 8: all pendant edges may stay blue, and restricting any path to the original host cannot increase its red count. The q=27 row uses F_3[t]/(t³−t−1), with base-three labels for coefficients. An independent yes/no threshold recursion checked both d and d+1 for every table row.

```js
function run(q) {
  const d3=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)%3];
  const norm=x=>(x%3+3)%3;
  const sq=x=>{if(q!==27)return x*x%q;
    const a=d3(x),v=Array(5).fill(0);
    for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=a[i]*a[j];
    for(let k=4;k>=3;k--){v[k-2]+=v[k];v[k-3]+=v[k];}
    return norm(v[0])+3*norm(v[1])+9*norm(v[2]);};
  const plus=(a,b)=>q===27?d3(a).reduce((s,x,i)=>s+3**i*norm(x+d3(b)[i]),0):(a+b)%q;
  const bit=j=>1n<<BigInt(j), all=bit(q)-1n;
  const Q=[...new Set(Array.from({length:q-1},(_,i)=>sq(i+1)))];
  const row=Array.from({length:q},(_,i)=>Q.reduce((s,x)=>s|bit(plus(i,x)),0n));
  const col=row.map((_,j)=>row.reduce((s,R,i)=>s|((R&bit(j))?bit(i):0n),0n));
  if(Q.length!==(q-1)/2 || row.some((R,i)=>(R|col[i]|bit(i))!==all||(R&col[i])))throw Error("tournament");
  const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
  const memo=new Map(), pick=new Map();
  function f(R,C,r){
    if(memo.has(R))return memo.get(R);
    const here=r+pop(C);let best=r;
    if(here>r)for(let j=0;j<q;j++)if(!(R&bit(j))){
      const h=Math.min(here,f(R|bit(j),C&col[j],r+1));
      if(h>best){best=h;pick.set(R,j);}
      if(best===here)break;
    }
    memo.set(R,best);return best;
  }
  const d=f(1n,col[0],1);let R=1n,C=col[0];
  const suffix=[0], common=[pop(C)];
  while(suffix.length<d){const j=pick.get(R);if(j==null)throw Error("no pick");
    suffix.push(j);R|=bit(j);C&=col[j];common.push(pop(C));}
  if(common.some((c,i)=>c+i+1<d))throw Error("bad witness");
  return {q,d,width:q-d,spare:q-d+1,suffix,common,states:memo.size};
}

console.log([3,7,11,19,23,27,31,43,47].map(run));
```
