# The full two-slab ledger for shallow ternary odd covers

December 10, 2026. This strengthens the [ten-cofactor obstruction](erdos7_shallow_ternary_two_slab_ten_repeat_obstruction_20261210.md) by retaining the full nine-entry table for local 5/7 resources and every macroblock capacity. With ternary depth at most two, the required number of distinct genuinely repeating 3-free cofactors is at least
\[
\begin{array}{c|rrrr}
 \text{live leaves} &5&6&8&9\\\hline
 \text{repeating cofactors} &11&12&17&20 .
\end{array}
\]
All conditions remain necessary only, with no restriction at other prime depths.

## Conditional demand on an individual leaf

With \(a,b\in\{0,1,2\}\) extras at the pure cofactors 5 and 7, respectively, the lower bound on the total extras \(n\) is the following array (rows \(a=0,1,2\), columns \(b=0,1,2\)):
\[
 D=\begin{pmatrix}10&9&8\\8&8&6\\6&5&5\end{pmatrix}.
\]
Use the same prime-slab product from the earlier note. At \(n=D_{ab}-1\), maximize over the number \(t\) of other prime labels, using the largest remaining prime weights in descending order with cap two and charging composite labels \(8/147\). The resulting nine maxima, rounded *up* to six decimals, are respectively
\[
 (0.694544,0.703571,0.725153;\
  0.685296,0.731196,0.678718;\
  0.708968,0.682994,0.723810).
\]
These are all below \(1463/2000\). For a fixed \(a,b\), discarding the bound for a smaller \(n\) cannot worsen the conclusion, since adding a dummy composite charge makes the relaxation monotone.

## A capacity test on the whole bank

Pure mod-3 and mod-9 rules give only the live block sizes \((3,2),(3,3),(3,3,2),(3,3,3)\), up to permutation. Any genuinely repeated cofactor can have its extra vector dominated by a single whole live block plus one marked live leaf: the visits from its depth-one and depth-two original rules. Missing visits may be filled for this upper relaxation. In particular, for the repeated cofactors 5 and 7 enumerate all such maximal vectors, with the all-zero vector separately accounting for a nonrepeating cofactor. All entries stay between zero and two. Enlarging these two resources cannot increase the local demand table, and also increases the extras billed to those two cofactors, so it only relaxes the test.

For fixed dominating vectors \(a_j,b_j\), let \(u_j=D_{a_jb_j}-a_j-b_j\). These are the residual demands after removing just those two cofactors. If \(t\) other cofactors repeat and \(t_i\) of their whole blocks are assigned to block \(i\), then \(\sum_i t_i=t\), and necessarily
\[
 \sum_j \max(0,u_j-t_{\operatorname{block}(j)})\le t.
\]
In the relaxed model the inequality is also sufficient: allocate one marked leaf to each unit of remaining demand, using at most one per cofactor and arbitrary extra visits after that. This is a small exact integer allocation, not a count of hypothetical actual covering systems. Enumerating it gives the table above.

## Replay

~~~js
const D = [[10,9,8],[8,8,6],[6,5,5]];
const weights = [[4n,15n],[10n,49n],
  ...[11n,13n,17n,19n,23n].map(p=>[10n,7n*p])];
for(let a=0;a<3;a++)for(let b=0;b<3;b++){
 const n=D[a][b]-1;
 for(let t=0;t<=n-a-b;t++){
  let all=1n,miss=1n;
  for(let i=0;i<weights.length;i++){
   const [x,y]=weights[i], c=i===0?a:i===1?b:Math.max(0,Math.min(2,t-2*(i-2)));
   all*=y;miss*=y-BigInt(c)*x;
  }
  const den=147n*all, num=den-147n*miss+8n*BigInt(n-a-b-t)*all;
  if(2000n*num>=1463n*den)throw Error('local bound');
 }
}
function optimum(sizes) {
 const block = sizes.flatMap((n,i)=>Array(n).fill(i));
 const opts = [block.map(()=>0)];
 for(let i=0;i<sizes.length;i++)for(let j=0;j<block.length;j++)
  opts.push(block.map((b,k)=>Number(b===i)+Number(k===j)));
 function possible(need,t,z=[],remaining=t) {
  if(z.length===sizes.length-1){
   const counts=[...z,remaining];
   return need.reduce((s,v,i)=>s+Math.max(0,v-counts[block[i]]),0)<=t;
  }
  for(let c=0;c<=remaining;c++)
   if(possible(need,t,[...z,c],remaining-c))return true;
  return false;
 }
 for(let R=0;R<=30;R++)for(let i=0;i<opts.length;i++)for(let j=0;j<opts.length;j++){
  const a=opts[i],b=opts[j],t=R-Number(i!==0)-Number(j!==0);
  if(t<0)continue;
  if(possible(a.map((v,k)=>D[v][b[k]]-v-b[k]),t))return R;
 }
}
console.log([[3,2],[3,3],[3,3,2],[3,3,3]].map(optimum)); // [11,12,17,20]
~~~
