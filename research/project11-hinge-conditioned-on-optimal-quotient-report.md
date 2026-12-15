# What the optimal quotient read does to the fresh hinge fault cost

[Euclid's optimal observer](https://github.com/eliottcassidy2000/absolute-shtuka/commit/0b6ba729030ebfe6ecb87417e2e84a6bc9bec501) reports the two marked quotient coordinates q₃,q₄ mod 25. It names the branch. Does prior knowledge of its higher digits also shorten a fresh one-lie consistency test? **Yes precisely at signed separation t=2:** four fresh reads suffice and are necessary. All three other nonzero separations still cost six. This uses the earlier reply as **trusted side information** and does not count its two reads in the fresh budget. If those replies can themselves be false, this is not the cost.

Surprisingly it never restricts the shared scalar on its own. In all twenty pullback charts the common normal's x₀ coefficient is nonzero. With x₃ and x₄ fixed, moving x₀ traverses every F₅ value of that scalar, so the [single excluded calibration value rule](https://github.com/eliottcassidy2000/math/blob/bc8ade56340c4643a7a5321ef32e95bcde45c25e/research/project11-hinge-fresh-one-lie-sharp-six.md) cannot explain the improvement. It is the **joint** relation of the shared value and the two transverse values that changes.

## Exact calculation

Use the actual [named-phase generator and pullback table](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md). Its input digit is x∈F₅⁵ relative to the fixed low residue u: the lifted quotient is u+5x. Each phase offers six projective covectors. The common invisible kernel has dimension two before reading any digits, so the full normalized reply vectors range over 125 points. Fix x₃,x₄; the rank of the total row matrix on the other three coordinates is exactly three for t=1,3,4 and exactly two for t=2, independent of d. Rank three means these measurements leave **all 125** observable input states; the known six-read result applies identically over every reported pair.

For t=2 the 25 pairs (x₃,x₄) give exactly five distinct affine sets of full normalized reply vectors at each d, with 25 vectors in each set. On each of these 25 distinct cases, the finite decision recursion below rules out depth three and supplies a depth-four projectively fresh tree. Each case is defined by a known pair of trusted digits; distinct pairs producing the same reply set use the same decision tree. The chart reference in this experiment is the all-zero word after subtracting the chart's offsets, as in the six-read result.

Append this block just before `const X=Table.find` in the linked pullback replay, which itself appends to the pinned mod-25 generator. It asserts all stated values and uses the whole legitimate six-covector palette per phase.

```js
function canRead(Q,depth){
 const A0=(1n<<BigInt(Q.length))-1n,N=Q[0].length;
 const masks=Array.from({length:N},()=>Array(5).fill(0n)), bad=new Set;
 Q.forEach((r,i)=>r.forEach((x,j)=>masks[j][x]|=1n<<BigInt(i)));
 function go(A,B,r,u,d){
  if(r>1||!(A|B))return true;
  if(!d)return false;
  const key=[A,B,r,u,d].join(":");
  if(bad.has(key))return false;
  for(let i=0;i<N;i++)if(!(u>>i&1)){
   let ok=true;
   for(let j=0;j<(r===1?1:5);j++){
    const M=masks[i][j];
    if(!go(A&M,(B&M)|(A&(A0^M)),r+(j!==0),u|(1<<i),d-1)){ok=false;break;}
   }
   if(ok)return true;
  }
  bad.add(key);return false;
 }
 return go(A0,0n,0,0,depth);
}
for(const T of Table){
 const rows=T.phases.flatMap(R=>R.map(v=>v.slice(0,5)));
 if(T.pairs[0][2][0]===0)throw Error("shared normal");
 if(rank(rows.map(v=>v.slice(0,3)))!==(T.t===2?2:3))throw Error("restricted rank");
 if(T.t!==2)continue;
 const rs=T.phases.flatMap(R=>R.filter(r=>r.slice(0,5).find(Boolean)===1).map(r=>r.slice(0,6)));
 if(rs.length!==30)throw Error("palette");
 const seen=new Set;
 for(const h3 of ds)for(const h4 of ds){
  const Q=[...new Set(D.filter(x=>x[3]===h3&&x[4]===h4).map(x=>rs.map(r=>mod(dot(r.slice(0,5),x)-r[5],5)).join("")))].sort();
  const k=Q.join(",");
  if(seen.has(k))continue;seen.add(k);
  const table=Q.map(s=>s.split("").map(Number));
  if(Q.length!==25||canRead(table,3)||!canRead(table,4))throw Error("adaptive depth");
 }
 if(seen.size!==5)throw Error("distinct affine slices");
}
console.log("20 actual charts; all 25 restricted cases have exact depth four");
```

This prices a finite observer after a trusted projection. It does not establish that the trusted digits, or the rank-two relation, survive terminal Witt elimination.
