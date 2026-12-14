# Two independent relations need eight ports at physical mod-five prices

Use [Hadamard's actual four-port circuit](https://github.com/eliottcassidy2000/math/commit/33c44f9ee8864e22059ee019bfa8e5bba82fbfbf) and the [completed four-center price table](https://github.com/eliottcassidy2000/math/commit/b11122817b5d97ed406f7209375038cd945669ce). The scaled common cost is L=(0,8,11,14,12) on F5. This is the physical cost in the marked linear-quota model, not a general extremal graph result in #600.

**Result.** Any two-dimensional space of feasible moves inside the support of a sparsest cheapest certificate moves at least eight coordinates. If it moves exactly eight, the coordinates split into two disjoint Hadamard four-port blocks; each block is parametrized by all four nonzero multiples of one linear form, the two forms independent. Every involved starting label is 1. In particular no two four-column circuits can overlap in the support of a sparsest cheapest certificate. This considers ties correctly: deleting a used coordinate at equal loss is already forbidden.

**Finite reduction.** Restrict to the h moved coordinates; all starting labels a_i∈{1,2,3,4}. A move at coordinate i is f_i(u), for nonzero forms f_i on F5². Two forms are independent, since the move parametrization is injective. Permute them to the front and choose their names as the two coordinate projections. The other forms are arbitrary multisets from 24 choices, with repetitions allowed; their labels stay attached to individual slots. Over uniform u every moved label is uniform in F5 and has average price 9. Since the starting point is optimal, Σ_i L(a_i)≤9h. Thus its surplus over 8h is at most h. For h≤8 at most two labels differ from 1, because each costs at least three extra. Enumerating just those placements covers all starting labels without a heuristic restriction.

For each moved forms list, compute the 24 nonzero-move margins for the all-ones starting point. The correction for replacing a starting 1 by a label a at a position where the form evaluates to t is
```
L(a+t)-L(a)-L(1+t)+8.
```
Its maxima over t are 5, 5, 10 for a=2,3,4. Under the surplus budget, total correction is at most 10 for h≤6, at most 15 for h=7, and at most 20 for h=8. The limiting test rejects a negative margin or a zero margin at any move having a deleted coordinate. Checking the minimum all-ones position first only discards candidates that already violate nonnegativity there.

The exact replay lists 593,775 normalized forms multisets through h=8. There is no passing case below eight. The unique passing normalized list at eight is the two complete scalar lines with all starting labels one. Each active scalar block's loss increases by 5; hence this witness is strict and physically realizable by the same disjoint, separately marked blocks as Hadamard's single circuit. If two four-column circuits overlapped, their distinct minimal-support relations would span a two-dimensional space supported on at most seven sites, impossible.

```js

const L=[0,8,11,14,12], F=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++)if(a||b)F.push([a,b]);
const V=F.map(([a,b])=>F.map(([x,y])=>(a*x+b*y)%5));
const D=L.map((_,a)=>L.map((_,t)=>L[(a+t)%5]-L[a]-L[(1+t)%5]+8));
const B=V.map(f=>f.map(t=>L[(1+t)%5]-8)), result=[];
for(let h=2;h<=8;h++){
 const w=[0,4], cur=B[0].map((v,i)=>v+B[4][i]);
 let seen=0, wins=[];
 function check(){
  seen++;
  let at=0;for(let j=1;j<24;j++)if(cur[j]<cur[at])at=j;
  const gain=h===8?20:h===7?15:10;
  if(cur[at]+gain<0)return;
  function test(i,a,j,b){
   const d1=i<0?null:V[w[i]],d2=j<0?null:V[w[j]];
   for(let u=0;u<24;u++) {const cost=cur[u]+(d1?D[a][d1[u]]:0)+(d2?D[b][d2[u]]:0); if(cost<0)return;if(cost===0&&w.some((f,k)=>(V[f][u]+(k===i?a:k===j?b:1))%5===0))return;}
   wins.push({forms:w.map(i=>F[i]),changes:[i,a,j,b]});
  }
  if(cur[at]>=0)test(-1,1,-1,1);
  for(let i=0;i<h;i++)for(let a=2;a<=4;a++)if(L[a]-8<=h){
   const v=cur[at]+D[a][V[w[i]][at]];
   if(v>=0)test(i,a,-1,1);
   if(h>=6&&a!==3)for(let j=i+1;j<h;j++)for(let b=2;b<=4;b++){
     if(L[a]+L[b]-16<=h&&v+D[b][V[w[j]][at]]>=0)test(i,a,j,b);
   }
  }
 }
 function forms(left,start){
   if(!left){check();return;}
   for(let i=start;i<24;i++){
     w.push(i);const bi=B[i];for(let j=0;j<24;j++)cur[j]+=bi[j];
     forms(left-1,i);w.pop();for(let j=0;j<24;j++)cur[j]-=bi[j];
   }
 }
 forms(h-2,0);result.push({h,seen,wins});
}
console.log(result);
```
