# Ten vertices is the exact mod-eight hidden-unit minimum

There is a strongly connected tournament A on ten vertices for which every positive power trace is zero modulo eight, although det(I−zA) is not 1 modulo two. Together with the [exhaustive arbitrary-pair exclusion through width nine](https://github.com/eliottcassidy2000/math/commit/4ca26f33060cabfa7079a0c0ec9829d08d10314d), this settles the mod-eight minimum at **10**. The second tournament in the witness can be transitive, as predicted by the [Frobenius strip reduction](https://github.com/eliottcassidy2000/math/commit/3b574db42ee7aacbdac09ca90f54acc69d538846).

Number vertices 0 through 9; each outgoing neighborhood, encoded with its vertex names as bit positions, is
```
670, 336, 698, 34, 200, 787, 557, 618, 221, 282.
```
The exact normalized determinant is
```
D(z) = 1 − 32z³ − 86z⁴ − 208z⁵ − 296z⁶ − 312z⁷ − 207z⁸ − 88z⁹ − 16z¹⁰.
```
Every coefficient of zD′ is divisible by eight. Since D(0)=1, the series −zD′/D proves the all-power trace claim. The coefficient at degree eight is odd. The fourth trace is 344, which is divisible by eight but not sixteen, so the exact matching depth is three.

## Smaller lifts at every higher dyadic precision

Replace every vertex by a transitive block of size s=2^(r−3), for r≥3. The [uniform transitive lift identity](https://github.com/eliottcassidy2000/abstract-structures/blob/6b257eca567e49bd54ab93bfedd242633ca3f788/matrix-tournament/dyadic-hidden-unit-six-vertex-seed-and-strong-lift.md) substitutes (1+z)^s−1 into D. Its derivative adds exactly r−3 digits of trace agreement; modulo two the substitution is z→z^s. This preserves strong connectivity, and the hidden coefficient moves to degree 2^r. Thus, for all r≥3, the minimum lies in **[2^r, 5·2^(r−2)]**, improving the former upper bound 3·2^(r−1). Only r=3 is settled by this new witness.

## Independent verification with exact integer arithmetic

```js
const masks=[670,336,698,34,200,787,557,618,221,282];
const n=masks.length;
const A=masks.map(m=>masks.map((_,j)=>BigInt((m>>j)&1)));
for(let i=0;i<n;i++){
  if(A[i][i]) throw Error("loop");
  for(let j=i+1;j<n;j++) if(A[i][j]+A[j][i]!==1n) throw Error("not a tournament");
  const reach=new Set([i]);
  for(const x of reach) for(let j=0;j<n;j++) if(A[x][j]) reach.add(j);
  if(reach.size!==n) throw Error("not strong");
}
const tr=[0n]; let P=A;
for(let j=1;j<=n;j++){
  tr.push(P.reduce((s,row,i)=>s+row[i],0n));
  P=P.map(row=>A.map((_,c)=>row.reduce((s,v,k)=>s+v*A[k][c],0n)));
}
const d=[1n];
for(let j=1;j<=n;j++){
  let x=0n;for(let i=1;i<=j;i++) x-=tr[i]*d[j-i];
  if(x%BigInt(j)) throw Error("Newton division");
  d.push(x/BigInt(j));
}
if(d.join()!=="1,0,0,-32,-86,-208,-296,-312,-207,-88,-16" ||
   d.some((x,j)=>x*BigInt(j)%8n) || d[8]%2n===0n || tr[4]%16n!==8n)
  throw Error("bad witness");
console.log(d.join());
```
