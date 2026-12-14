# Channeling the Hamilton cycles through both endpoint banks

For a strong tournament of order n≥3 let M_ij count Hamilton paths from i to j, a_i and b_i be its start and end margins, H the total, and C the number of directed Hamilton cycles counted modulo rotation. Distinguish the open entries i→j from the closing entries j→i. A closing path completes one Hamilton cycle with the edge j→i. Rotation gives exactly one closing path per cycle for each possible start, and one for each possible end. In both directions this is an exact transportation constraint:

    for each fixed i: sum_(j→i) M_ij = C;
    for each fixed j: sum_(j→i) M_ij = C.

Equivalently, the matrix `Mclose_ij = M_ij 1_(j→i)` has *every* row and every column sum C; the open matrix has margins a−C and b−C. For each vertex i, the path sets starting or ending there are disjoint. Exactly (n−2)C closing paths avoid both endpoints there, so
```
a_i+b_i ≤ H−(n−2)C.
```
Strict positivity of all start counts implies strong connectivity. A strong tournament has C≥1: take a longest directed cycle; a vertex with both orientations to the cycle could be inserted, while if each outsider sees it uniformly then strong connectivity gives an edge from the outsiders the cycle beats to the outsiders that beat the cycle. Insert its two endpoints at a cycle edge. A starting cycle exists since a strong nontrivial tournament has a directed cycle.

## Two completely genuine marginal boards cannot always glue

Take a transitive order 1,...,n and reverse just 1→n, n≥4. The directed natural-order Hamilton cycle is the only one: any cycle must use n→1 and all other steps increase. There is one increasing Hamilton path, plus one using n→1 for every partition of the interior vertices into those before n and after 1. Hence H=2^(n−2)+1. Both the start and end boards are positive; the start at 2 has 2^(n−3) paths and the end at n−1 has 2^(n−3). Relabel the end board alone to put its top count at 2. Each board is still individually genuine, with the same total, and each passes every one-bank constraint, not just finite congruences. Taken together they demand a_2+b_2=H−1, impossible by the shared cycle-channel budget. This rejects every possible underlying tournament, not merely the reference orientation.

## A quadratic improvement for each marked endpoint

[The endpoint-preserving insertion](https://github.com/eliottcassidy2000/math/blob/1bd2b1a241e0965648fdff9cdfa83262cdef5bac/research/heraclitus_chan_pak_marked_endpoint_insertion_and_rectangle_defect_20261214.md) also gives a compression that retains C but forgets how the closing entries are distributed. Fix j. For i→j, moving i just after its last in-neighbor sends a path in M_ij to a path with the same end j and a start u with i→u. (An in-neighbor exists by strong connectivity and cannot be j.) Thus M_ij≤sum_(i→u) M_uj. Sum weighted by M_ij over i→j, using that every internal edge pays its endpoint product once and the total outside this set is exactly C. With U=b_j−C this gives
```
3 sum_(i→j) M_ij² ≤ U² + 2UC = b_j²−C².
```
The reversed statement holds per row with open entries i→j and right side a_i²−C². This only constrains a marked endpoint board; it does not characterize Hamilton totals or solve Chan–Pak.

The distinction is an exact two-perspective transport constraint, analogous to [the proper-face Kummer quotient](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) but with an actual missing joint witness, [Darby's incompatible overlapping cones](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf) for marginal laws that cannot share a marking, and [Petersen's marked dodecahedral cover](https://github.com/eliottcassidy2000/math/commit/12990671b75180477e70756b43697d6f270bbebd) for recovering a cyclic orientation before taking its quotient. No arithmetic transfer is claimed.

Replay tests all 1,096 labeled tournaments of orders 3 through 5, including 570 strong ones.

```js
let count=0,strong=0;
for(let n=3;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let g=0;g<1<<E.length;g++){
  const A=Array.from({length:n},()=>new Uint8Array(n));
  E.forEach(([i,j],t)=>A[(g>>t&1)?i:j][(g>>t&1)?j:i]=1);
  const M=Array.from({length:n},()=>new Int32Array(n));let cycs=0;
  function dfs(s,v,R){if(!R){M[s][v]++;cycs+=A[v][s];return;}for(let j=0;j<n;j++)if((R>>j&1)&&A[v][j])dfs(s,j,R^(1<<j));}
  for(let i=0;i<n;i++)dfs(i,i,((1<<n)-1)^(1<<i));
  const row=M.map(s=>s.reduce((a,b)=>a+b,0)),col=Array.from({length:n},(_,j)=>M.reduce((a,b)=>a+b[j],0));
  const H=row.reduce((a,b)=>a+b,0),C=cycs/n;count++;
  if(!row.every(v=>v>0))continue;strong++;
  if(!Number.isInteger(C))throw Error("cycle");
  for(let j=0;j<n;j++){
   const U=M.reduce((s,r,i)=>s+(A[i][j]?r[j]:0),0),S=M.reduce((s,r,i)=>s+(A[i][j]?r[j]**2:0),0);
   const T=M[j].reduce((s,a,i)=>s+(A[j][i]?a*a:0),0);
   if(U!==col[j]-C||3*S>col[j]**2-C**2||3*T>row[j]**2-C**2||row[j]+col[j]>H-(n-2)*C)throw Error(JSON.stringify({n,g,j}));
  }
 }
}
console.log({count,strong});
```
