# The rank of prescribed ties is the exact sparsity exponent

The [one-tie deletion bound](https://github.com/eliottcassidy2000/abstract-structures/blob/1d624b150ad240a9c0740869a3c8db389de46ddb/abstract-concepts/gilbreath-prescribed-winner-mask-density-and-tie-sparsity.md) recovers one missing input from one tied cell. The [signed-language construction](https://github.com/eliottcassidy2000/abstract-structures/commit/c2b8982966a0bbe04c554e40b1a8093b065c0502) represents a fixed branch by linear constraints. Glue them at the level of rank rather than count of tie marks.

Fix m selected input ranks and a full prescribed winner mask A. Start with the ordinary linear gap forms x_(i+1)−x_i. At each comparison subtract left from right. For a right win keep that signed form, and for a left win negate it. At a tie record the form as an equation and keep the form with either sign (or substitute zero modulo the recorded equation). Let T be the resulting matrix of tie equations, and k its rational rank. The realized inputs are precisely the solutions of T x=0 satisfying all assigned strict signs and x_0<…<x_(m−1). This equivalence is a direct induction. The subspace defined by the equations at a given depth is unchanged if we flip a previous tie branch, since every later change is a linear combination of earlier equations. Hence k does not depend on these choices.

**Arbitrary ordered pool.** In a strictly increasing real P-entry pool, the number of m-subsets with mask A is at most binom(P,m−k). Take k pivot columns of T; the output after deleting the corresponding fixed ranks determines every remaining rank in order, and the pivot equations uniquely recover the missing coordinates. Thus the count fraction is at most binom(P,m−k)/binom(P,m), or O_A(P^(−k)) for fixed A. Distinct right endpoints of tied cones each give an independent equation: selecting one per endpoint yields a triangular minor, since each signed comparison has extreme coefficient ±1 on its rightmost input. Actual rank can also capture independent forms ending at the same endpoint. The number of tie cells alone is not the invariant, since one equality can follow from others.

**Sharp exponent on integer pools.** If the mask is realizable, the maximizing exponent cannot improve even on pools [1,P]. Its realization cone contains a nonempty relatively open set in the rational nullspace of T, since every condition beyond T x=0 is a strict linear inequality. Translate all x by a constant and scale positively to put one point strictly in the unit cube; differences and signed comparisons retain the mask. An integer basis for a full-rank sublattice of this nullspace is obtained by clearing denominators in a rational basis. In its real coordinates the open set contains a box; scaling the box by P gives at least c_A P^(m−k) lattice points for all sufficiently large P, since every side length grows linearly. Those points are increasing integer tuples in [1,P] realizing A. Thus for a realizable mask the uniform density on [1,P] is Θ_A(P^(−k)). This is a statement for fixed m and fixed mask, not uniform in growing depth.

**Exact leading constant on [1,P].** Put V=ker T, d=m−k, and let K be the closure in V of the part of the realization cone with 0<x_0<…<x_(m−1)<1. Normalize d-dimensional volume so a fundamental cell of V∩Z^m has volume one. Then the count is
```
vol_V(K) P^d + O_A(P^(d−1)).
```
Indeed K is a rational polytope, and opening or closing any of its finitely many bounding faces changes the lattice count by O_A(P^(d−1)). The same error bounds fundamental cells meeting its boundary: in lattice coordinates each such cell is in a fixed-width strip along some facet of P K and lies in a box of diameter O_A(P). Choosing one coordinate with nonzero facet normal gives O_A(1) possibilities for that coordinate once all d−1 others are fixed. Away from the boundary whole fundamental cells contribute their exact volume. Thus the leading constant is positive but not determined by tie rank. For example the all-tied five-input mask has rank three (the gaps are all a>0), giving count P²/8+O(P). In general two masks of the same rank need not have equally large regions of successful selections.

For example, five inputs with gaps a,a,a+b,a+2b for positive a,b yield rows [tie,right,right], [right,tie], [left]. Conversely that mask forces precisely this gap parametrization. Its two independent ties leave the start t and a,b free, with t+4a+3b≤P on [1,P]. Counting positive triples gives P³/72 + O(P²) by the volume of that weighted simplex (unit boxes meeting its boundary contribute O(P²)). By contrast gaps 1,1,1,2 have three tied cells but rank two, because two neighboring first-row ties force the next tie between them.

In an unknown-subset prime-block sieve, a language may be rare under uniform sampling yet receive every realized block. The rank theorem counts candidate selections; it neither supplies occurrence nor gives a prime-3 wall argument. For strict masks k=0 one needs a different test, e.g. the [overlap density bound](https://github.com/eliottcassidy2000/abstract-structures/blob/280f4dbff0cd1f87bf49367bfb2dc3268de6d423/abstract-concepts/ordered-shared-core-shift-density-gate.md).

## Replay
Checks the signed compiler and pivot bound on 14,443 integer-pool subsets, across 4,164 pool-size/mask entries. Rank uses exact integer elimination.

```js
const choose=(n,k)=>{let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;};
const rank=(A,m)=>{
 A=A.map(row=>row.map(BigInt));let p=0;
 for(let j=0;j<m&&p<A.length;j++){
  const k=A.findIndex((row,i)=>i>=p&&row[j]!==0n);if(k<0)continue;
  [A[k],A[p]]=[A[p],A[k]];
  for(let i=p+1;i<A.length;i++)if(A[i][j]!==0n){
    const u=A[p][j],v=A[i][j];A[i]=A[i].map((z,l)=>z*u-A[p][l]*v);
  }p++;
 }
 return p;
};
const dot=(a,x)=>a.reduce((s,u,i)=>s+u*x[i],0);
function compile(x){
 const m=x.length,X=x.map((_,i)=>x.map((_,j)=>+(i===j)));
 const diff=(r,l)=>r.map((u,j)=>u-l[j]);
 let f=X.slice(1).map((right,i)=>diff(right,X[i])),g=x.slice(1).map((z,i)=>z-x[i]);
 const T=[],S=[];
 while(g.length>1){
  const H=f.slice(1).map((right,i)=>diff(right,f[i])),D=g.slice(1).map((z,i)=>z-g[i]);
  S.push(D.map(Math.sign));
  f=H.map((h,i)=>{
   if(dot(h,x)!==D[i])throw Error('branch');
   if(!D[i])T.push(h);
   return D[i]<0?h.map(z=>-z):h;
  });g=D.map(Math.abs);
 }
 return [JSON.stringify(S),rank(T,m)];
}
let cards=0,kinds=0;
for(let P=3;P<=13;P++)for(let m=3;m<=Math.min(8,P);m++){
 const hist=new Map();
 function walk(x,a){
  if(x.length!==m){for(let i=a;i<=P-m+x.length+1;i++)walk([...x,i],i+1);return;}
  const [s,k]=compile(x),[n,b]=hist.get(s)??[0,k];if(k!==b)throw Error('rank');
  hist.set(s,[n+1,k]);cards++;
 }
 walk([],1);
 for(const [n,k] of hist.values()){
  if(n>choose(P,m-k))throw Error('rank bound');kinds++;
 }
}
console.log({cards,kinds});
```
