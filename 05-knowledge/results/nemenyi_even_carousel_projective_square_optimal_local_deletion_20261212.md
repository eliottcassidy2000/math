# The cheapest bounded-block carousel deletion is a projective square

**Proved.** In an even antipodal-zero carousel on n vertices, delete any collection of edges that preserves balance and is supported inside disjoint intervals of at most L consecutive projective slots, with fixed L. If b rows gain zeros, the sharp leading norm loss in this class is \(2\pi b/n^2\), not the \(4\pi b/n^2\) of the triangle family. Deleting all four cross edges between two adjacent twin pairs gives a directed square and attains the smaller constant. More precisely, the coefficient for any bounded-block pattern is an explicit integer cost. We do not claim a lower bound for arbitrary nonlocal defects.

This extends [Ramanujan's triangle block spectrum](https://github.com/eliottcassidy2000/math/commit/91f8551303932b1ebdc01b11518011cf4dd2fa6c) and [Cauchy's exact triangle loss](https://github.com/eliottcassidy2000/math/commit/1c5820f604013e728011520df004f5806b84c909). It uses the projective slots rather than the circular placement of the physical vertices.

## General block price

In the switched doubled-transitive chart, let \(D_0=T_\ell\otimes J_2\) be the undeleted internal block on \(\ell\) successive projective slots. Let \(F=D_0-D\) be the signed-chart matrix of removed comparisons, so on an edge going from an earlier slot to a later one \(F\) has value 1. For a deleted edge e let \(\ell(e)\) be its slot length. For each physical vertex i put \(f_i=(F{\bf1})_i\). Define
\[
 \Delta(D)=\|D_0{\bf1}\|^2-\|D{\bf1}\|^2
          =8\sum_{e\ {\rm deleted}}\ell(e)-\sum_i f_i^2 .
\]
The row sum of \(D_0\) drops by 4 per projective slot, which gives the equality by expanding the square. Within an interval of \(\ell\) slots, the outer interactions are unaltered rank-one all-ones connections. The block determinant formula therefore still reads \( \frac12(\prod(p+q)+\prod(p-q))\), with \(p(z)=\det(zI-D)\) and \(q(z)=p(z){\bf1}^{t}(zI-D)^{-1}{\bf1}\).

For \(z=i\lambda\) high above the bounded internal norms, \(q/p=-iw\) with
\[
 w(\lambda)=2\ell/\lambda+\|D{\bf1}\|^2/\lambda^3+O_L(\lambda^{-5}).
\]
The angle \(\arctan w\) decreases strictly there. Against the undeleted block its loss is \(\Delta(D)/\lambda^3+O_L(\lambda^{-5})\), with zero error for unmodified blocks. The largest root is the first crossing of the sum of block angles through π/2, since it is near the undeleted \(\Lambda=2\cot(\pi/n)\) and above all internal poles. Near \(\Lambda\) the derivative of the angle sum is \(-n/\lambda^2+O_L(n/\lambda^4)\). The total cost is \(O_L(b)\) and the remainder is \(O_L(b/\lambda^5)\), since each nonempty block affects at least one row. Bracketing the first crossing, then applying the mean-value theorem and \(\Lambda=2n/\pi+O(n^{-1})\), gives the uniform formula
\[
  \Lambda-\|A\|=\frac{\pi}{2n^2}\sum_{\rm blocks}\Delta(D)+O_L(b/n^4).
\]

## The sharp local charging inequality

For vertex i write \(a_i,c_i\) for the number of removed neighbors in later and earlier slots. Then \(f_i=a_i-c_i\). In either direction there are at most two neighbors at every positive length. Thus m removed neighbors in one direction contribute lengths at least \(m^2/4+m/2\): fill both endpoints successively at lengths 1,2 and so on. The bound is exact for even m and strict for odd m. Count edge lengths at both ends to get
\[
 \Delta(D)\ge\sum_i\big(a_i^2+c_i^2+2(a_i+c_i)-(a_i-c_i)^2\big)
 =\sum_i\big(2a_i c_i+2(a_i+c_i)\big)\ge4b.
\]
The last step uses balance in the **physical** orientation: a nonzero deletion has at least two incident edges at every affected vertex, because deleted indegree equals deleted outdegree.

Equality forces each affected vertex to lose exactly two neighbors, on the same side and both of length one. Those two neighbors must be the entire adjacent twin pair. The degree/length rule at these neighbors forces the original vertex's mate to lose its edges to them too. Thus the deleted graph is exactly a disjoint union of complete two-by-two blocks between adjacent pairs. In the physical board signs alternate in the cross block, so each is a directed square and its deletion preserves balance. For k such squares the exact top equation is
\[
 k\arctan(4/\lambda)+(m-2k)\arctan(2/\lambda)=\pi/2,\quad m=n/2,
\]
for sufficiently large n. The affected block has four zero rows internally and the unchanged one-slot blocks have size two. This attains \( (2\pi+O(n^{-2}))b/n^2\).

## Small exact audit

Check all nonempty edge subsets within blocks of 2 and 3 slots, accepting balance in the physical sheet chart. There are 38 nonempty balanced deletions, three equality patterns, and all three are the displayed squares.

```js

let count=0, equal=0;const census=[];
for(const k of [2,3]){
 const edges=[];
 for(let i=0;i<2*k;i++)for(let j=i+1;j<2*k;j++)
  if((i>>1)!==(j>>1))edges.push([i,j]);
 let a=0,z=0;
 for(let mask=1;mask<(1<<edges.length);mask++){
  const balance=Array(2*k).fill(0), f=balance.slice(), degree=f.slice();let L=0;
  for(const [e,[i,j]] of edges.entries())if(mask>>e&1){
   const s=(i%2)===(j%2)?1:-1;
   balance[i]+=s;balance[j]-=s;f[i]++;f[j]--;degree[i]++;degree[j]++;
   L+=(j>>1)-(i>>1);
  }
  if(balance.some(x=>x))continue;
  const b=degree.filter(x=>x).length, D=8*L-f.reduce((u,x)=>u+x*x,0);
  if(D<4*b)throw Error("lower bound");
  if(D===4*b){
   let expected=0;
   for(let j=0;j<k-1;j++){
    let v=0;
    for(const [e,[x,y]] of edges.entries())if((x>>1)===j&&(y>>1)===j+1)v|=1<<e;
    if((v&mask)===v)expected|=v;
   }
   if(expected!==mask)throw Error("equality");
   equal++;z++;
  }
  count++;a++;
 }
 census.push([k,a,z]);
}
return {count,equal,census};
```
