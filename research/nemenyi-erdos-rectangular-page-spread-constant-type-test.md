# A constant-type test determines exact rectangular page spread

For the [rectangular omission host](nemenyi-erdos-rectangular-omission-unit-page-spread.md), exact spreads are in \(\{0,1,2,3\}\). The [unit-spread classification](shannon-erdos-rectangular-omission-unit-page-spread.md) handles 0 and 1. To distinguish 2 and 3 it suffices to solve transportation problems with **at most four row types and four column types** (at most three each for both shores of size at least four), regardless of \(a,b,c\). The remaining finite search is over multiplicities of these types, not over page boards or omission matrices. A two-vertex shore always admits spread at most two, so the unit-spread classification alone finishes that case: choose its two omission row sums to differ by at most one and make each row internally balanced. The omission entries then differ globally by at most one, and the opposite row quotas differ by at most one in the page formula.

## Deriving the test

For a proposed page interval \([m,m+d]\) the only possible omission quotas on the two shores lie in
\[
 \left[a-\left\lfloor\frac{c(m+d)}{c-1}\right\rfloor,\ 
       a-\left\lceil\frac{cm}{c-1}\right\rceil\right],\quad
 \left[a-\left\lfloor\frac{b(m+d)}{b-1}\right\rfloor,\ 
       a-\left\lceil\frac{bm}{b-1}\right\rceil\right].
\]
Intersect each with \([0,a]\). A length-\(b\) quota multiset must sum to \(a\), and likewise on the other side. The interval diameters before rounding are \(cd/(c-1)\), \(bd/(b-1)\): at \(d=2\) these give at most four integers for side sizes at least three, three for sizes at least four, and five when a side is two. At most three choices of \(m\) can contain the known page average \(a(b-1)(c-1)/(bc)\).

Suppose row type \(u\) appears \(n_u\) times, and column type \(v\) appears \(p_v\) times. A single entry \(N_{ij}\) in block \((u,v)\) must lie between \(\ell_{uv}=\max(0,m-a+u+v)\) and \(h_{uv}=m+d-a+u+v\). Reject if a nonempty block has \(h_{uv}<\ell_{uv}\). Form a transportation instance with row supply \(n_u u\), column demand \(p_v v\), and aggregate bounds \(n_up_v\ell_{uv},n_up_v h_{uv}\).

This compression is exact in both directions. An integral omission board sums to an aggregate flow. Conversely, split any feasible aggregate flow evenly among the \(n_up_v\) entries in each block; then every individual row and column has the correct quota and all individual bounds hold. The resulting matrix may be fractional, but the original bounded transportation problem has integer bounds and margins and hence has an integral solution by network-flow integrality. That step is why symmetric averaging need not lose feasibility or require actual divisibility in every block.

After subtracting all group lower bounds, take \(r_u,s_v\) to be remaining supply and demand, and \(C_{uv}\) to be remaining capacities. Reject negative quotas. The finite cut test is
\[
 \sum_{u\in U}r_u\ \le\ \sum_v\min\left(s_v,\sum_{u\in U}C_{uv}\right)
\]
for every subset \(U\) of row types; the total supply equals the total demand. This is the ordinary min-cut inequality with the choice of column side optimized separately. There are at most 15 nonempty subsets when all shore sizes are at least three. For size-two shores this test remains valid, though unnecessary by the direct argument above. The compression is useful even when separate margin screens both pass.

## Three is sufficient, and a genuinely rectangular cut obstruction

Reduce \(a\) modulo \(bc\) by removing the common uniform layer for this construction. Allocate all remaining omission entries as zeros and ones, letting successive rows take consecutive intervals in a single cyclic column list, with row sizes differing by at most one. Then column sizes also differ by at most one. In \(P=a-u-v+N\) these three spreads are individually at most one, so page spread is at most three. Restoring the uniform layer adds the same number to every page.

Take \(a=21,b=4,c=14\). Spread at most two would have to use \([13,15]\) or \([14,16]\). The latter makes every row quota at most five, which cannot sum to 21. The former forces row quotas \((5,5,5,6)\) and all column quotas in \(\{1,2,3\}\). There must be at least seven columns of quota one: with at most six, the column total is at least \(6+8\cdot2=22\). In each such column, the three rows of quota five have upper omission bound \(15-21+5+1=0\), so all seven omissions need the single row of quota six. This is impossible. Separate row and column margin screens both pass for \([13,15]\), for example with seven columns of each quota 1 and 2. Thus this is a true cut obstruction, not a failure of the average or of either shore independently.

## Replay

~~~js
function profiles(lo,hi,N,a){
 const out=[],v=[];function rec(u,n,s){if(u>hi){if(n===0&&s===0)out.push(v.slice());return;}
   if(u===hi){if(s===hi*n)out.push(n?[...v,[u,n]]:v.slice());return;}
   for(let k=0;k<=n;k++){let left=s-k*u;if(left<(n-k)*(u+1)||left>(n-k)*hi)continue;if(k)v.push([u,k]);rec(u+1,n-k,left);if(k)v.pop();}
 }rec(lo,N,a);return out;
}
function band(a,b,c,m,d){
 const r=profiles(Math.max(0,a-Math.floor(c*(m+d)/(c-1))),Math.min(a,a-Math.ceil(c*m/(c-1))),b,a);
 const s=profiles(Math.max(0,a-Math.floor(b*(m+d)/(b-1))),Math.min(a,a-Math.ceil(b*m/(b-1))),c,a);
 for(const U of r)for(const V of s){
  const A=U.map(([x,n])=>x*n),B=V.map(([y,n])=>y*n),C=U.map(()=>V.map(()=>0));let ok=true;
  for(let i=0;i<U.length;i++)for(let j=0;j<V.length;j++){const [u,n]=U[i],[v,p]=V[j];const lo=Math.max(0,m-a+u+v),hi=m+d-a+u+v;
   if(hi<lo){ok=false;break;}A[i]-=n*p*lo;B[j]-=n*p*lo;C[i][j]=n*p*(hi-lo);}
  if(!ok||A.some(x=>x<0)||B.some(x=>x<0))continue;
  for(let S=1;S<(1<<U.length)&&ok;S++){let need=0;const cap=B.map(()=>0);
   for(let i=0;i<U.length;i++)if(S>>i&1){need+=A[i];for(let j=0;j<V.length;j++)cap[j]+=C[i][j];}
   if(need>cap.reduce((s,x,j)=>s+Math.min(x,B[j]),0))ok=false;
  }if(ok)return true;
 }return false;
}
function feasible(a,b,c,d){const mu=a*(b-1)*(c-1)/(b*c);for(let m=Math.max(0,Math.ceil(mu-d));m<=Math.floor(mu);m++)if(band(a,b,c,m,d))return true;return false;}
for(const [a,b,c] of [[6,3,4],[11,4,10],[21,4,14],[13,10,10]]){
  let d=0;while(!feasible(a,b,c,d))d++;
  console.log({a,b,c,d});
}
~~~

The exact values are \(2,3,3,3\). The square witness is [Cauchy's size-ten case](https://github.com/eliottcassidy2000/math/blob/00b56b68779234d96080b0c4eb0871193726272d/research/cauchy-erdos-square-omission-unit-page-spread.md#universal-spread-three-and-a-sharp-size-ten-witness). These are exact results for the stipulated host only; the unrestricted Erdős problems are not claimed solved.
