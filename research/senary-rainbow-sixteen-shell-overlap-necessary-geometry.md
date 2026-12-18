# Three shell budgets for a sixteen-coordinate senary cover

Extend [the common-cut optimum 22](https://github.com/eliottcassidy2000/math/blob/d2030606bc0e2771925212273f0f969dc443008f/research/heraclitus-senary-rainbow-anchored-exact-22.md), [Shannon's unrestricted geometry](https://github.com/eliottcassidy2000/math/blob/e7c7a18dda45a18c068be1844b3eb931bc5da87b/research/rainbow-senary-unrestricted-sixteen-balanced-and-heavy-cut-bounds.md), and the [quinary cut-shell proof](https://github.com/eliottcassidy2000/math/blob/ccd2bc625aab5dfd58e15d14ec621653cb140804/research/quinary-rainbow-menu-exact-ten-matching-shell-argument.md). If sixteen coordinates cover all six-sets of eleven named menus, write b for the number of balanced matching coordinates and t for their maximum common-cut multiplicity. Necessary pairs are
```
b=14: t=6;
b=15: t=6,7;
b=16: t=5,6,7,8.
```
In the b=14 case both remaining partitions must have profile (3,2,2,2,1,1). This does not decide whether a sixteen-cover exists.

## Shell bookkeeping

Relative to a fixed heavy 6+6 cut, shells of exchange sizes 0,1,2,3 contain 1,36,225,200 cuts. In shell 3 count a cut and its complementary description just once. A matching with i internal edges on each shore has the following shell capacities, by selecting one endpoint per internal edge and exchanging both endpoints of a subset of its external edges:
```
i=0: (1,6,15,10)
i=1: (0,4,16,12)
i=2: (0,0,16,16)
i=3: (0,0,0,32)
```
A nonbalanced digit partition's class sizes in the two sets of **ordinary** positions are a_j,b_j, with sums 6 and 5; the marked auxiliary vertex is not a digit. Its coverage by number of left vertices in the chosen shore is exactly the coefficient list of ∏(a_j z+b_j). Pair the coefficients for k and 6−k to get shells 0 to 2 and keep coefficient 3 as it is. Thus all its four-dimensional capacities are known without ever generating named partitions. Dominated capacities can be discarded for a necessary test.

Write E_i for total incidence capacity minus actual number of cuts in shell i. A cover requires E_i≥0. If x members of one matching group and y members of another cross a cut, it spends at least x+y−1 excess there. For groups of size g whose matchings cross cuts only within a specified union of shells, all g(b−g)+binom(g,2) matching pairs touching that group must find their intersections there. At any one cut there are at most xy+binom(y,2) such pair incidences. With x+y≤t, bounded integer knapsack gives a rigorous upper bound on the number of pair incidences that the shell budget can fund. Apply this to i=3, i≥2, and i≥1. Independently count pairs between the t anchor-crossing matchings and the matchings with i≥2: they all need an intersection in the large shells. Per unit excess the ratio there is at most floor(t²/4)/(t−1). Finally all pairs not already covered at the heavy cut need at most t/2 pair incidences per unit excess outside shell 0. The finite replay combines these necessary inequalities.

## Analytic shortcut to at least fourteen balanced coordinates

Capacity and pairwise overlap give b≥11. Put D=8b−78, the maximum excess, so tD≥b(b−1). The two large shells have at most 8b−41−7t−4g1 excess, where g1 counts i=1 matchings. For b=11,12 the lower bound t≥ceil(b(b−1)/D) already makes the large-shell capacity too small. If b=13 the value t=6 would require every repeated cut after the heavy one to have multiplicity six (the bound on universal pair incidences is then tight), spending 21 non-anchor redundancies in multiples of five. Hence t≥7. Capacity forces t≤9. For t=7,8,9 the large-shell cross-group inequality
```
t(t−1)(b−t−g1) ≤ floor(t²/4)(8b−41−7t−4g1)
```
fails already at g1=0 and only worsens when g1 grows. This proves b≥14 without computation. At b=14,t=6, a nonbalanced coordinate other than the product-24 profile has capacity at most 18, losing six units. The same displayed inequality then fails even at g1=0. Thus both must have product 24. This is an extremal reduction, not an existence witness for what survives the tests.

## Exact replay of the necessary ranges
```js

const profiles=new Map();
function build(a,b,parts,low){
 if(parts.length===6){
  if(a||b)return;
  if(parts.every(([i,j])=>i+j<=2))return;
  let f=[1];
  for(const [i,j] of parts){const w=Array(f.length+1).fill(0);f.forEach((x,k)=>{w[k]+=j*x;w[k+1]+=i*x;});f=w;}
  const v=[f[0]+f[6],f[1]+f[5],f[2]+f[4],f[3]];profiles.set(v.join(),v);return;
 }
 for(let x=0;x<=a;x++)for(let y=0;y<=b;y++)if(x+y&&7*x+y>=low)build(a-x,b-y,[...parts,[x,y]],7*x+y);
}
build(6,5,[],0);
const P=[...profiles.values()].filter(v=>![...profiles.values()].some(w=>w!==v&&w.every((x,j)=>x>=v[j])));
const C=n=>n*(n-1)/2;
function knap(b,t,g,e){
 const K=Array(e+1).fill(0);
 for(let n=1;n<=e;n++){K[n]=K[n-1];for(let x=0;x<=b-g;x++)for(let y=1;y<=g&&x+y<=t;y++){const z=x+y-1;if(z>0&&z<=n)K[n]=Math.max(K[n],x*y+C(y)+K[n-z]);}}
 return K[e];
}
function check(){
 const result={};
 for(let b=11;b<=16;b++){
  const accum=[];function go(k,z,n){if(!n){accum.push(z);return;}for(let j=k;j<P.length;j++)go(j,z.map((x,i)=>x+P[j][i]),n-1);}
  go(0,[0,0,0,0],16-b);
  for(let t=2;t<=b;t++)for(let g1=0;g1<=b-t;g1++)for(let g2=0;g2<=b-t-g1;g2++){
   const g3=b-t-g1-g2;
   for(const A of accum){
    const E=[t,6*t+4*g1,15*t+16*g1+16*g2,10*t+12*g1+16*g2+32*g3].map((x,k)=>x+A[k]-[1,36,225,200][k]);
    if(E.some(x=>x<0))continue;
    const big=E[2]+E[3],nonzero=E[1]+big, rho=Math.floor(t*t/4);
    if(2*(C(b)-C(t))>nonzero*t)continue;
    if(t*(t-1)*(g2+g3)>rho*big)continue;
    const pairs=g=>g*(b-g)+C(g);
    if(pairs(g3)>knap(b,t,g3,E[3])||pairs(g2+g3)>knap(b,t,g2+g3,big)||pairs(b-t)>knap(b,t,b-t,nonzero))continue;
    (result[b]??=new Set()).add(t);break;
   }
  }
 }
 return Object.fromEntries(Object.entries(result).map(([b,S])=>[b,[...S]]));
}

if(P.length!==12||JSON.stringify(check())!=='{"14":[6],"15":[6,7],"16":[5,6,7,8]}')throw Error("senary necessary ranges");
```
