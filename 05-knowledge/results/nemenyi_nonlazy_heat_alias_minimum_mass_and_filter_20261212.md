# Sharp visible mass and filter minima for exact no-hold heat aliases

For distinct reduced signatures in the [complete no-hold alias classification](https://github.com/eliottcassidy2000/math/commit/85062ebc581845a72a429ed65feac0c1db2ac945), realized by physical odd blocks, the sharp extrema are:

| Objective | Minimum | With that minimum, sharp other cost |
|---|---:|---:|
| Visible fixed-site mass in each signature | 2,312 | growing filter 265447707525 |
| Growing filter G | 225 | 15,300 visible fixed sites in each |

These are two extreme points, not a claim about the entire Pareto frontier. Visible mass excludes the growing families and any fixed sites already invisible after reduction. The result is about exact aliases of reduced signatures, not copying a signature or taking finite precision.

## Arithmetic cost at a traded conductor

Fix a reduced odd conductor d. A physical block yielding it has size db, with gcd(db,G)=b, so b|G. At every prime p|d the exponent of b equals that in G. Divide b and G by the entire part g of G supported on primes of d. The normalized block multiplier b'=b/g is now a unit at d and an odd divisor of G/g. It costs db=dg b'. Its signed phase is a(G/g)/b' up to sign, where a is the matched dyadic unit. Multiplication by a unit and inversion permute the signed doubling orbits. Thus for lower bounds we may parameterize phases by the signed residue of b' and ignore g≥1 until the end.

Each class has a unique odd representative t in [1,d−1]. All possible odd multipliers in that class are t+2dj or 2d−t+2dj for j≥0. Since t+(2d−t)=2d, its normalized weight must belong to S_t=⟨t,2d−t⟩. This drops the restriction to divisors for a lower bound. Any finite choices of these multipliers can be realized together by taking their lcm as filter (and then possibly relabeling the phase orbits by the resulting unit). This connects the [complementary-pair construction for field prices](https://github.com/eliottcassidy2000/abstract-structures/commit/a59203a525fc7d4f385a97aa778f4a8ab53afd73) to exact alias costs, a different optimization.

An alias must move a nonzero constant weight on at least two signed doubling orbits at some d, with zero sum among orbit moves. Every moved orbit needs a positive weight in each of its phases on at least one side. Its cost on that side is at least d times the sum of its odd representatives. With cost cap 2,312, scanning odd d≤2,312 leaves only:

| d | normalized cap | eligible orbit representative lists | least sum in each list |
|---:|---:|---|---|
| 17 | 136 | (1,15,13,9); (3,11,5,7) | 38; 26 |
| 31 | 74 | (3,25,19,7,17); (5,21,11,9,13) | 71; 59 |

Exactly two orbits can move at either candidate. Their opposite constant difference is a normalized integer q≥1; each orbit has length h. In a phase with odd representative t we need two weights z,z+q both in S_t. Let m_t(q) be the least possible z in the cap, or infinity if none exists. The total normalized mass is at least hq+Σ_t m_t(q), summing across the two moved orbits. This bound allows arbitrary common baselines and arbitrary nonnegative block counts. The exact test below keeps only q=34 at d=17, with zero baselines and normalized mass 136. At d=31 none is feasible. Since any original G-part g>1 would multiply this mass, equality forces g=1. It also leaves no budget for other visible conductors.

At this minimum both orbits must each carry 34 in every phase on their respective sides. For odd t>1, the only nonnegative solution of t a+(34−t)b=34 is a=b=1: subtract 34b and use gcd(t,34)=1 to get a−b divisible by 34, and the size bounds exclude other multiples. The class t=1 can instead use 34 copies of 1. Thus the least filter is the lcm of t and 34−t for t in {3,5,7,9,11,13,15}; it is 265447707525, already divisible by 33. Use both complementary blocks at each phase, including 1 and 33. With their lcm as G these are valid blocks, and each signature uses eight fixed blocks of total mass 17·4·34.

## Minimum filter regardless of mass

If odd G≤225, it has at most nine positive divisors, by direct enumeration. Each traded phase at conductor d needs a normalized multiplier dividing G/g and distinct phases use distinct multipliers. So two orbits require 2h≤9, giving h≤4. Since d divides 2^h−1 or 2^h+1, the only d with at least two orbits in this range is 17. At conductor 17 both orbits demand all eight signed phase classes among divisors of G coprime to 17. For odd G≤225 the first and only qualifying G is 225, by the exact divisor test below.

At G=225 the divisors are 1,3,5,9,15,25,45,75,225. The phase corresponding to the class of multiplier 225 has it as its sole allowed divisor. Hence every nonzero balanced orbit transfer has q divisible by 225. Taking q=225 at every phase of the corresponding orbit is feasible because a representative divisor of 225 occurs in every class; repeat that block as needed. Thus minimum mass at this filter is 17·4·225=15,300.

## Exact finite certificate (JavaScript)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function orbits(d){
 const seen=new Set(),out=[];
 for(let t=1;t<d;t+=2)if(gcd(t,d)===1&&!seen.has(t)){
  let u=t, orb=[];
  while(!seen.has(u)){
   seen.add(u);orb.push(u);
   let r=2*u%d;u=r%2?r:d-r;
  }
  out.push(orb);
 }
 return out;
}
const B=2312, keep=[];
for(let d=3;d<=B;d+=2){
 const cap=Math.floor(B/d);
 const R=orbits(d).filter(o=>o.reduce((a,b)=>a+b,0)<=cap);
 if(R.length>=2)keep.push([d,cap,R]);
}
if(JSON.stringify(keep.map(x=>[x[0],x[2].length]))!=="[[17,2],[31,2]]")throw Error("orbit screen");
let answers=[];
for(const [d,cap,os] of keep){
 const h=os[0].length;
 const bank=os.flat().map(t=>{
  const x=Array(cap+1).fill(false);x[0]=true;
  for(let a=1;a<=cap;a++)x[a]=!!(x[a-t]||x[a-(2*d-t)]);
  return x;
 });
 for(let q=1;h*q<=cap;q++){
  const m=bank.map(x=>x.findIndex((hit,i)=>hit&&x[i+q]));
  if(m.every(a=>a>=0)){
   const mass=d*(h*q+m.reduce((a,b)=>a+b,0));
   if(mass<=B)answers.push([d,q,mass]);
  }
 }
}
if(JSON.stringify(answers)!=="[[17,34,2312]]")throw Error("mass search");
let filters=[];
for(let G=1;G<=225;G+=2){
 const D=Array.from({length:G},(_,i)=>i+1).filter(t=>G%t===0);
 if(D.length>9)throw Error("divisor cap");
 if(new Set(D.filter(t=>t%17).map(t=>Math.min(t%17,17-t%17))).size===8)filters.push(G);
}
if(String(filters)!=="225")throw Error("filter search");
```
