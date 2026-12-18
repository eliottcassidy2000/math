# Two square seams: an exact marked-path formula and a nonmonotone witness

**PROVED** for the defined reversal tournaments, with the finite count at radii 9 and 16 checked independently by path-subset recursion. The [single-seam nesting recurrence](https://github.com/eliottcassidy2000/math/blob/a14b29e538ad8ae032f4e13a2599441c34cb1613/research/heraclitus-radius-tip-chord-gauss-cap-square-jumps-chan-pak.md) keeps one matching. For two square thresholds A<B, keep both former departing matchings as independently named flip sets inside the transitive order 1,…,B: reverse i<j when i+j∈{A,B} and i≥2. This is a marked tournament construction, not the graph of simultaneous cap membership.

## What two nested matchings do together

Their undirected union is a disjoint collection of paths. Degrees are at most two and any cycle would have to alternate the two reflections i↦A−i and i↦B−i. Two successive steps move a label by a fixed nonzero shift ±(B−A), so a finite cycle cannot close. Moreover any directed decreasing run in the tournament has at most two edges. From either reversed seam a downhill step ends below its midpoint. If it uses the smaller seam, it cannot continue downhill; if it uses the larger seam, at most one further downhill step from the smaller seam is possible. This bounds maximal decreasing runs by three vertices without asserting independent seam responses.

## A formula that keeps both sets of flips marked

For every flipped pair e=(i,j) with i<j replace its contribution by
```
ordinary increasing indicator + t_e · (adjacent j→i indicator − adjacent i→j indicator).
```
The resulting sum over vertex orders is multilinear. Its value at all t_e=1 is the Hamilton path count; setting t_e=0 forgets just that flip. The coefficient associated to a subset F can be computed without permuting the unmarked vertices:

1. Orient each edge of F as either forced forward or forced backward. Its sign is − for forward and + for backward. Discard an assignment that fails to form a vertex-disjoint union of directed paths, ignoring unused vertices.
2. Contract each nontrivial path to a marked block, recording its first and last vertices. For each order of the blocks, require that the last vertex of every block be less than the first vertex of the next. (If that inequality fails, an increasing string of unmarked vertices cannot connect them either.)
3. For each unmarked vertex v count the block gaps in which v is admissible: before the first start, after the last end, or between the preceding end and following start, with both inequalities strict. Multiply these numbers over the unmarked vertices.
4. Sum those products over block orders and multiply by the product of the forced-arrow signs. Sum over orientations of F.

This is an exact coefficient formula: expanding the edge indicators selects one signed forced adjacency per chosen edge; all remaining consecutive arrows must increase. Once each unmarked vertex has chosen a gap, the order within the gap is unique. The empty term is one. For example one flip i<j gives coefficient 2^(j−i−1)−1_(j=i+1), since i→j can force an adjacency in the increasing path only for consecutive labels. For two seams the orientation scan is local on the alternating paths, but the gap counts still couple blocks in different components. Treating components as independent without also checking those gaps would be an extra assumption.

## A sharp warning against monotone seam accumulation

For A=9 and B=16, the four counts (neither, A only, B only, both) are
```
1, 37, 496479, 476093.
```
The A seam alone increases the transitive count by 36; when B is already present it **decreases** the count by 20,386. The mixed coefficient after identifying all variables on each seam and evaluating the cross part at both weights 1 is −20,422. These neighboring squares retain a genuine interaction: neither a product rule nor one-seam monotonicity transfers. No coverage of the Chan–Pak spectrum is inferred.

```js
function count(n,sums){
 const a=new Int32Array(n);
 for(let i=1;i<=n;i++)for(let j=1;j<=n;j++)if(i!==j){
  const flip=Math.min(i,j)>=2&&sums.includes(i+j);
  if((i<j)!==flip)a[i-1]|=1<<(j-1);
 }
 const N=1<<n,D=new Float64Array(N*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let S=1;S<N;S++)for(let j=S;j;j&=j-1){
  const b=j&-j,i=31-Math.clz32(b),x=D[S*n+i];if(!x)continue;
  for(let t=a[i]&~S;t;t&=t-1){const h=t&-t;D[(S|h)*n+31-Math.clz32(h)]+=x;}
 }
 return D.slice((N-1)*n).reduce((a,b)=>a+b,0);
}
if([[],[9],[16],[9,16]].map(s=>count(16,s)).join()!=="1,37,496479,476093")throw Error("seams");
```
All intermediate integers are bounded by 16!, below 2^53.
