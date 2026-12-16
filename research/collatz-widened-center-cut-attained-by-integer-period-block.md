# The limiting widened center cut is attained by an integer period block

The optimum of the **continuous limiting inventory problem** is exactly 325+181/2002 additional centers per widening unit. In fact there is a literal integer **increment bank** at the inventory period T=9,513,504: 3,092,748,912 fresh centers, 888T products, and distance at least 192T. Thus on either rail one can take any finite exact optimizer at an initial widening in the stable endpoint range and add this same integer increment for each step D↦D+T. The count goes up by exactly the cut increment. In particular, from each already certified widening 4,16,64, the rounded lower bound is the integer optimum on its entire arithmetic progression D+kT in this affine-board model. This is not a claim for untested residue classes, nor a new Collatz theorem. Arbitrary integer widths here mean the affine inventory parameter, not that every such width comes from a legal number of extra halvings.

## Mechanism and replay

Use [the integer type increment](https://github.com/eliottcassidy2000/math/blob/f7035afdd2fc75d080b96ff9b85e7194a4f60980/research/collatz-widened-center-period-and-drift.md), the [common cut slope](https://github.com/eliottcassidy2000/math/blob/8b1e5483ed2eef643713810c314448be37e1fcb5/research/collatz-widened-center-cut-common-rational-slope.md) and the [base inventories](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md). In each open chamber of endpoint slopes, multiply the full per-period type census by the endpoint-numerator width. These are the stock increments themselves, without dividing by T. Reflection preserves the type increments on the other rail. Endpoint order is stable for D≥4: ordering the pairs (slope, intercept) lexicographically, each adjacent difference at D=4 is nonnegative and its derivative is nonnegative, and this holds on both rails. The complete inventory, including unpriced products, is maintained throughout.

All above-four types are selected in full. Below-four types are unused. Integer counts for the exactly-four types and all 30 mask read counts are given below. The integer replay verifies physical product stock, distance on all 1,023 nonzero input differences, the forced-center count, and equality with the price bound. No floating point optimization is needed to replay it. The witness is an increment in multiplicity space, not a synchronized assertion about the actual address locations in the old and new board. At each new width select distinct representatives anew, apply the grouped CRT lift, and add the two read vectors. Every cut gains at least 192T.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const pop=x=>x.toString(2).replace(/0/g,"").length;
const dot=(a,b)=>pop(a&b)%2;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cost=a=>prices.get(a)??0;

const byN=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){let n=j*Z[i][0]*242/Z[i][1];if(n>=31*242)continue;byN.set(n,(byN.get(n)??0)|(1<<i));}

const u=new Map();
for(let n of byN.keys())for(let k=0;k<n;k++){let g=gcd(n,k),id=[k/g,n/g].join('/');if(!u.has(id))u.set(id,[]);u.get(id).push(n);}
const R=39312,T=R*242;
const L=Z.flatMap(([a,b,d],i)=>[[(d+a-b)*R/a,i],[(d+a+11*b)*R/a,i]]).sort((a,b)=>a[0]-b[0]);
let start=0, mask=0, types=new Map,seed=A.map(()=>0);
for(const [end,i] of L){const q=end-start;if(mask&&q){
for(const ns of u.values()){
  const v=A.map(()=>0);let is=false;
  for(const n of ns){let a=byN.get(n)&mask;if(!a)continue;const ix=A.indexOf(a);if(ix<0)throw Error("bad mask "+a);v[ix]++;if(a===584)is=true;}
  if(is)seed=seed.map((a,j)=>a+v[j]*q);
  else if(v.some(Boolean)){const k=v.join(",");types.set(k,(types.get(k)??0)+q);}
}}mask^=1<<i;start=end;}
const all=[...types].map(([k,n])=>[k.split(",").map(Number),n]);
const costV=v=>v.reduce((a,z,j)=>a+z*cost(A[j]),0);
const c=seed.slice();let bought=0;
for(const [v,q] of all)if(costV(v)>4){bought+=q;v.forEach((z,j)=>c[j]+=q*z);}
const medium=all.filter(([v])=>costV(v)===4);
const y=[[0,83160],[1,166320],[2,166320],[3,249480],[4,249480],[5,332640],[6,498960],[7,498960],[8,498960],[9,498960],[10,498960],[11,498960],[12,997920],[13,997920],[14,997920],[15,3659040],[16,3659040],[17,1995840],[18,7318080],[19,14636160],[20,997920],[21,180652032],[22,7318080],[23,2439360],[24,11753280],[25,21954240],[26,7318080],[27,220867416],[55,137280],[57,205920],[58,205920],[64,274560],[65,1552320],[74,3516480],[75,411840],[76,3104640],[77,6209280],[78,13970880],[79,4656960],[80,2936736],[81,3397680],[82,86486400],[83,6795360],[86,13590720],[87,4530240],[88,4828032],[92,204345504],[93,2851200],[118,43908480],[121,389426400],[125,47900160],[126,47900160],[128,9679824],[129,26943840],[130,19160064],[135,3088800],[136,6177600],[137,6177600],[138,12355200],[139,163088640],[140,81544320],[141,18347472],[142,18347472],[143,65070720],[146,36694944],[147,48926592],[148,73389888],[149,97853184],[150,2471040],[151,146779776],[154,17297280],[158,24216192]];
const x=[321890976,228324096,456648192,0,591405408,134757216,321890976,228324096,0,0,0,913296384,684972288,0,228324096,0,228324096,228324096,228324096,684972288,0,134757216,0,321890976,684972288,0,228324096,228324096,684972288,684972288];
for(const [i,q] of y){const [v,k]=medium[i];if(q<0||q>k||!Number.isInteger(q))throw Error("inventory");bought+=q;v.forEach((z,j)=>c[j]+=q*z);}
if(bought!==3092748912||bought!==325*T+181*T/2002||x.some((z,j)=>z<0||z>c[j]||!Number.isInteger(z)))throw Error("budget");
if(x.reduce((a,b)=>a+b,0)!==888*T||x[A.indexOf(584)]!==72*T)throw Error("read length and anchors");
for(let u=1;u<1024;u++)if(x.reduce((a,z,j)=>a+z*dot(A[j],u),0)<192*T)throw Error("distance");
return [bought,x.reduce((a,b)=>a+b,0)];
```
