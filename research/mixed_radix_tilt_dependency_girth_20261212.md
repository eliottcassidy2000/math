# Mixed-radix exact mixing and the shortest surviving prime support

Independently and concurrently, [Ramanujan's quotient-cycle proof](https://github.com/eliottcassidy2000/math/commit/c0e206ade3be7ff0ca0ae03a7542db2ae2531aad) obtains the same girth diagnostic. This note gives a direct interval proof and topological decoder.

This extends [Euler's dyadic tilt classification](https://github.com/eliottcassidy2000/abstract-structures/blob/445e80beabfac063190e2b04ac1ab02f9f6c9749/staircase-moments/classify-optimal-dyadic-tilt-schedules.md). Work on the circle R/Z. Factor i is a uniform arithmetic-progression shift of length b_i≥2 and increment t_i. Put L=∏b_i, the total number of addresses. The exact mixing question is whether the first L−1 characters vanish. This is the arithmetic-progression case of the classical [Hajós factorization setting](https://geodesic.mathdoc.fr/item/MZ_1942__47_168963/); the dependency graph below also diagnoses how many distinct prime coordinates the first detectable obstruction can need.

## Unitarity forces the grid

Assume the first L−1 characters vanish. The weighted evaluation matrix of characters 0,…,L−1 at the shift atoms has orthonormal rows. There are at most L atoms, so it is square and unitary. Its columns have equal squared norm one and are pairwise orthogonal: by the geometric series the atom differences are integer multiples of 1/L, with all residues present. Changing one digit by one proves t_i=a_i/L modulo one. Translations to center individual factors have no effect on character zeros. Conversely, on this grid the vanishing condition is exactly uniformity on Z/L, or uniqueness of all mixed digits. Had the digit weights been arbitrary positive probabilities, unitarity also forces every factor to be uniform, by taking ratios of two individual address weights differing in one coordinate.

The rest assumes grid increments, even when the schedule fails to mix. For each p^e∥L put c_i(p)=min(e,v_p(a_i)), s_i(p)=v_p(b_i), and d_i(p)=c_i(p)+s_i(p). Use v_p(0)=∞. A character of order m=∏p^{k_p} restricts to an eigenvalue of order p^{max(0,k_p−c_i(p))} in each prime coordinate on the step a_i/L. The geometric sum for factor i vanishes precisely when k_p≤d_i(p) for every p and at least one k_p>c_i(p).

## Pure reads and directed edges

The pure p-power characters are all killed iff the intervals (c_i(p),d_i(p)] of positive length partition {1,…,e}. Necessity uses Σ_i s_i(p)=e: no mass is available for an overlap or for a truncated interval. If this fails, a character supported at one prime survives.

Once all pure tests pass, every level k of p has a unique owner: the factor whose interval contains k. Form the directed graph on factors with an edge i→j if some prime p has s_j(p)>0 and d_j(p)>d_i(p). Such an edge says that choosing the top level in j's p-interval can block i.

**Exact diagnostic.** The least number of distinct prime divisors of the order of a surviving character is the directed girth of this graph, with infinity for a DAG.

For one direction, if a character survives, each owner of any nonzero level must be blocked by another selected prime level, since that owner already has a nontrivial step at its own level. The owner of the blocking level is another vertex and the inequality yields a directed edge. Thus the selected owners contain a directed cycle, of length at most the number of selected primes.

For the converse, choose a shortest directed cycle and label each edge by a witnessing prime. The labels must be distinct. Indeed if i→j and u→v share p, the two different target intervals at p are disjoint and one ends later. If v is later, i→v is a shortcut; if j is later, u→j is a shortcut. Either shortens the cycle, and no shortcut is a self-loop because its witnessing inequality is strict. Now choose the top level of the target interval for each cycle prime, with level zero elsewhere. Only the cycle vertices are owners. Each is blocked by its outgoing edge, so this character survives. It uses precisely the cycle length many primes.

## Exact schedules and a higher-order obstruction

For a DAG take a topological ordering and set B_i equal to the product of all earlier radices. Then B_i divides a_i (as a residue modulo L), and a_i/B_i is coprime to b_i. For a prime dividing b_i, the graph orders the positive p-intervals chronologically, so the ending valuation of the previous radices is exactly c_i(p). For any other prime, all earlier p-intervals must end at or before c_i(p), otherwise there would be a backward edge. This gives the assertions. Conversely such an ordering uniquely decodes the first digit modulo the first radix, then divides by that radix and repeats. On one prime the graph cannot cycle once the interval checks pass, recovering the dyadic scales and the prime-power analogue.

Pure and pairwise tests need not suffice on multiple primes. At L=30, take lengths (2,3,5) and increments (5,2,3)/30. The dependency graph is a directed triangle: all characters supported on at most two primes vanish, but an order-30 character survives. There are analogous cycles of any length at least two on distinct primes: for radix p_i use an increment numerator divisible by every prime except p_i and p_(i+1), with cyclic indexing. This is an actual obstruction to separate-prime certification, not to exact mixing when the graph is acyclic. It makes no claim about noisy observations or the optimal Sobolev decay of schedules that do not mix exactly.

## Exact replay

The replay compares the graph diagnostic to the literal finite geometric-sum test for every choice of increment residues in five small radix lists: 360,792 schedules in total.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a, v=(a,p,e)=>{let t=0;while(t<e&&a%p===0){a/=p;t++;}return t;};
function cert(b,a){
 const N=b.reduce((x,y)=>x*y,1), primes=[];let R=N;
 for(let p=2;p<=R;p++)if(R%p===0){let e=0;while(R%p===0){R/=p;e++;}primes.push([p,e]);}
 const r=b.length, G=Array.from({length:r},()=>Array(r).fill(false));
 for(const [p,e] of primes){
  const f=a.map((x,i)=>[v(x,p,e),v(b[i],p,e)]);
  for(let k=1;k<=e;k++)if(f.filter(([c,s])=>c<k&&k<=c+s).length!==1)return 1;
  for(let i=0;i<r;i++)for(let j=0;j<r;j++)if(f[j][1]&&f[j][0]+f[j][1]>f[i][0]+f[i][1])G[i][j]=true;
 }
 const d=G.map(r=>r.map(e=>e?1:Infinity));for(let k=0;k<b.length;k++)for(let i=0;i<b.length;i++)for(let j=0;j<b.length;j++)d[i][j]=Math.min(d[i][j],d[i][k]+d[k][j]);
 return Math.min(...b.map((_,i)=>d[i][i]));
}
function literal(b,a){
 const N=b.reduce((x,y)=>x*y,1),ds=a.map(x=>N/gcd(N,x));let min=Infinity; 
 for(let j=1;j<N;j++)if(ds.every((t,i)=>j%t===0||(j*b[i])%t!==0)){
   let m=N/gcd(N,j),s=0;for(let p=2;p<=m;p++)if(m%p===0){s++;while(m%p===0)m/=p;}
   min=Math.min(min,s);
 }return min;
}
const cases=[[2,3,5],[2,2,3],[2,6],[3,4],[2,2,2,3]];
const result=[];
for(const b of cases){
 const N=b.reduce((x,y)=>x*y,1),a=b.map(()=>0);let checks=0; 
 function f(k){if(k===b.length){checks++;if(cert(b,a)!==literal(b,a))throw Error(JSON.stringify({b,a}));return;}for(let j=0;j<N;j++){a[k]=j;f(k+1);}}f(0);result.push([b,checks]);
}
console.log(result);
```
