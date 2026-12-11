# Sharp seven-symbol frontier rate at every radius

Combining the [one-bad-slice theorem](https://github.com/eliottcassidy2000/math/commit/4fe8dff7b95ef0382cd7692f7e98fb4cbe610ed3) and the [five-slice exclusion](https://github.com/eliottcassidy2000/math/commit/f69b5942f39c2c8c667ddea43fe49d84236e013f) left mixtures of two, three, or four nonpermutive slices. All three are excluded uniformly over the permutive companions. Therefore for every radius R the maximum for a gate with at least one nonpermutive slice is

    1 − (2−2 cos(π/7))/7^R,

attained only by the one-bad-slice configurations already classified there. With M=7^(R−1), their number is 588 M · 14^(M−1).

## Cancel the companions in the Perron vector's three marked prefix reads

Work with the unnormalized 3×3 folded count matrices and number M of slices, so the normalizing denominator is 7M. Write B for the sum of t bad slices and P for the sum of the M−t permutive count matrices. Simultaneously relabel rows and columns into decreasing order of a nonnegative Perron vector x=(1,u,v), 1≥u≥v≥0. All six possible orders must be retained; cyclic coordinate changes alone need not sort x.

Each permutive count matrix has row and column sums 7. For every k, the sum of the first k entries of its image of x is therefore at most 7∑_(i≤k)x_i: the vector of column weights on those rows has entries in [0,7] and sum 7k. Consequently, if the unnormalized rate were at least 7M−1/5, necessarily

    ∑_(i≤k) (Bx)_i ≥ (7t−1/5)∑_(i≤k) x_i  (k=1,2,3).

This argument eliminates all permutive companions at once. It does NOT require them to commute with B or to preserve the sorted ray.

For a bad count matrix replace A by the table C_ij=∑_(a≤i,b≤j) A_ab, including the common coordinate reordering above. Since x=(1−u)(1,0,0)+(u−v)(1,1,0)+v(1,1,1), componentwise domination of C preserves each required inequality in the same direction on the entire order triangle. There are just 25 maximal tables. We may enlarge the bank by allowing arbitrary mixtures of all 25 maximal tables, even if some picked tables originally came from different coordinate reorderings. For t=2,3,4, the respective 325, 2925, 20475 multisets give **no feasible point** in the triangle. This stronger rational exclusion at deficit 1/5 suffices since 2−2cos(π/7)<1/5.

## Exact replay

All tests are integer arithmetic. The feasible polygon, if nonempty, is bounded and has a vertex at an intersection of two independent boundary lines, even if it collapses to a segment or singleton. Check the intersection homogeneously, without division. The positive control t=1 leaves exactly one maximal table.

```js
const orders=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const tab=new Map();
for(let w=0;w<7**6;w++){
 let z=w,g=[0];
 for(let i=1;i<7;i++){g.push(z%7);z=Math.floor(z/7);}
 if(new Set(g).size===7)continue;
 const A=Array(9).fill(0);
 for(let a=1;a<=3;a++)for(let i=0;i<7;i++){
  const b=(g[(i+a)%7]-g[i]+7)%7;
  if(b)A[3*(a-1)+Math.min(b,7-b)-1]++;
 }
 tab.set(A.join(','),A);
}
if(tab.size!==4208)throw Error('matrix census');
const prefix=(A,p)=>Array.from({length:9},(_,r)=>{
 let s=0;for(let i=0;i<=Math.floor(r/3);i++)for(let j=0;j<=r%3;j++)s+=A[3*p[i]+p[j]];
 return s;
});
const candidates=[...tab.values()].flatMap(A=>orders.map(p=>prefix(A,p)));
const sum=v=>v.reduce((x,y)=>x+y,0);
candidates.sort((x,y)=>sum(y)-sum(x));
const front=[];
for(const a of candidates)if(!front.some(b=>b.every((v,i)=>v>=a[i])))front.push(a);
if(front.length!==25)throw Error('dominance frontier');

function feasible(S,t){
 const w=35*t-1;  // five times the required prefix ratio
 const L=[[-1,0,1],[1,-1,0],[0,1,0]]; // lines a*u+b*v+c >= 0
 for(let i=0;i<3;i++){
  const [x,y,z]=S.slice(3*i,3*i+3);
  L.push([5*(y-x)-(i>=1?w:0),5*(z-y)-(i>=2?w:0),5*x-w]);
 }
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  const [a,b,c]=L[i],[d,e,f]=L[j];
  let den=a*e-b*d;
  if(!den)continue;
  let u=b*f-c*e,v=c*d-a*f;
  if(den<0){den=-den;u=-u;v=-v;}
  if(L.every(([a,b,c])=>a*u+b*v+c*den>=0))return true;
 }
 return false;
}
const want=[[25,1],[325,0],[2925,0],[20475,0]];
for(let t=1;t<=4;t++){
 let checked=0,hit=0;
 function visit(i,l,S){
  if(l===t){checked++;hit+=Number(feasible(S,t));return;}
  for(let j=i;j<front.length;j++)visit(j,l+1,S.map((x,u)=>x+front[j][u]));
 }
 visit(0,0,Array(9).fill(0));
 if(checked!==want[t-1][0] || hit!==want[t-1][1])throw Error('mixture '+t);
 console.log({t,checked,hit});
}
```

The transferable step is a rank of comparisons rather than one scalar norm. For any folded prime alphabet where the permutive matrices are doubly stochastic after normalization, these ordered prefix inequalities cancel their unknown contribution exactly enough for a finite Pareto search. The complexity at larger alphabets is not evaluated here.
