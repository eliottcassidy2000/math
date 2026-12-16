# Endpoint reflection gives a fifteen-phase rail gap

For the [grouped widened center budget](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md), let S be the available read-price at the mandatory mask-584 centers and B the sum of the excess above four at all other centers. The lower certificate on extra centers is ceil((1872D−S−B)/4). The subscripts +,− refer to the two signed rails.

**Theorem.** At every actual widening D=4^h, the pair of differences (S₊−S₋,B₊−B₋) is the following row indexed by h mod 15:
```
(-2,2), (0,-6), (10,-2), (-2,2), (0,-6),
(2,-2), (-2,2), (8,-6), (2,-2), (-2,2),
(0,-6), (2,-2), (6,2), (0,-6), (2,-2).
```
In particular the signed total stock price has least period 15. The two **rounded lower certificates** are never more than two centers apart. At h≡2,12 the plus lower certificate is exactly two smaller; at h≡1,4,10,13 the minus lower certificate is one or two smaller. At h≡7 the plus certificate can be smaller by one or tie. At the remaining phases they tie. No assertion is made about new optimal-primal inventories beyond the known widening rows. The separate [18-center upper bound on the gap of true optima](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md) uses inventory transport rather than this cut price.

## Reflection, including the half-open boundary

Write a plus base order as mᵢ=D(aᵢM+dᵢ)/bᵢ+(1−D). Take the minus root M'=K−M−12 on the [rail reflection](https://github.com/eliottcassidy2000/math/blob/1b89cdf85a7ff5670f869159dac33f32a4b3c5c8/research/collatz-325-centers-reflection-and-three-boundary-exceptions.md), with K the common reflection parameter. The minus base order is D aᵢK/bᵢ−mᵢ−12D. For wrap j, put n=242 j aᵢ/bᵢ. Reflection P→nDK/242−P identifies the minus strip with the plus strip with opposite half-open endpoints. Coincident wrap slopes use the same n and all their incident bits are handled together. At large roots, the product cap retains precisely n<31·242: no allowed wrap has equality. This is an asymptotic large-root chart, not a statement about exceptional roots.

In the normalized center coordinate c=242P/n−DM the endpoints for row i are
```
Lᵢ(D)=((dᵢ−bᵢ)D+bᵢ)/aᵢ,   Rᵢ(D)=((dᵢ+11bᵢ)D+bᵢ)/aᵢ.
```
They do not depend on j. Only these at most twenty centers can change their stock, or switch between mandatory and ordinary. This localization accounts for the wider banks without enumerating their products. At each such center form the two row masks using [Lᵢ,Rᵢ) and (Lᵢ,Rᵢ]. For every n with n(DM+c)/242 integral, intersect this mask with the rows present at slope n to obtain the product's read mask. Tally the total price there and check whether a mask 584 occurs. If it does, the contribution is entirely to S; otherwise the excess above four goes to B. This recomputes both ledgers rather than attributing the full difference to only those endpoints whose ownership changes.

## Why a finite residue replay suffices

An endpoint c=(uD+b)/a lies on the product grid for a given n exactly when
```
n(Ma+u)D+nb ≡ 0 (mod 242a).
```
Every intersection comparison of two endpoints is stable from D=1 onward: the replay checks that every positive crossing of two distinct endpoint lines is strictly below 1. Therefore the complete endpoint test depends only on residues of D modulo the least common multiple of the individual congruence periods, 2,378,376. The powers of four have preperiod two and subsequent period 990 modulo this integer. The exact endpoint ledger replay verifies a period-15 output across both transient residues and the full orbit. Since 15 divides 990, the period then holds for all h. The total's output rules out the proper divisors 1,3,5.

This is the signed analogue of [localizing a weighted deficit before aggregation](https://github.com/eliottcassidy2000/math/blob/6c90fabc9cdc13467c1b4a2d71e406716a4c211d/research/gilbreath-first-moment-localized-pair-sieve-deficit.md): here endpoint contributions may cancel, unlike the nonnegative deficits in that prime-sieve comparison. It provides no prime-sieve saving, no minimum square radius and no Collatz termination statement.

## Replay (Node.js)

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]].map(t=>t.map(BigInt));
const M=373421865n, P=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const N=new Map();
for(let i=0;i<10;i++)for(let j=1n;j<=30n;j++){
 let n=j*Z[i][0]*242n/Z[i][1];if(n>=31n*242n)continue;
 N.set(n,(N.get(n)||0)|(1<<i));
}
function diff(D, full=false) {
 const bounds=Z.map(([a,b,d])=>[D*d+(1n-D)*b,D*d+(1n+11n*D)*b,a]);
 const records=[], seen=new Set();let dp=0,dm=0,seed=0,bonus=0;
 for(const [lo,hi,b] of bounds)for(const a of [lo,hi]){
  let g=gcd(a,b),key=[a/g,b/g].join('/');if(seen.has(key))continue;seen.add(key);
  let u=0,v=0,w0=0,w1=0,anch0=false,anch1=false;
  for(let i=0;i<10;i++){
   const [x,y,z]=bounds[i]; if(a*z>=x*b&&a*z<y*b)u|=1<<i;
   if(a*z>x*b&&a*z<=y*b)v|=1<<i;
  }
  for(const [n,I] of N)if((n*(D*M*b+a))%(242n*b)===0n){
   w0+=P.get(u&I)||0;w1+=P.get(v&I)||0;
   anch0||=(u&I)===584;anch1||=(v&I)===584;
  }
  const bs=(anch0?w0:0)-(anch1?w1:0), bb=(anch0?0:Math.max(0,w0-4))-(anch1?0:Math.max(0,w1-4));
  seed+=bs;bonus+=bb;
  if(full&&(bs||bb))records.push([key,u,v,w0,w1,anch0,anch1,bs,bb]);
 }
 return {D:String(D),seed,bonus,total:seed+bonus,records};
}
const E=Z.flatMap(([a,b,d])=>[[d-b,b,a],[d+11n*b,b,a]]);
let T=1n;
for(const [u,b,a] of E)for(const [v,c,d] of E){
 const k=u*d-v*a,z=c*a-b*d;
 if(k*z>0n&&((k<0n?-k:k)<=(z<0n?-z:z)))throw Error("late crossing");
}
for(const [u,b,a] of E)for(const [n] of N){
 const m=242n*a,k=n*(M*a+u),q=m/gcd(k,m);T=T*q/gcd(T,q);
}
if(T!==2378376n)throw Error("congruence modulus");
const expected=[[-2,2],[0,-6],[10,-2],[-2,2],[0,-6],[2,-2],[-2,2],[8,-6],[2,-2],[-2,2],[0,-6],[2,-2],[6,2],[0,-6],[2,-2]];
let r=1n;const seen=new Map();
for(let h=0; ; h++){
 if(seen.has(r)){if(seen.get(r)!==2||h!==992||990%15)throw Error("residue orbit");break;}
 seen.set(r,h);
 const v=diff(T+r);
 if([v.seed,v.bonus].join()!==expected[h%15].join())throw Error("rail phase "+h);
 r=r*4n%T;
}
if([1,3,5].some(t=>expected.every((z,h)=>z[0]+z[1]===expected[h%t][0]+expected[h%t][1])))throw Error("nonminimal period");
console.log("Exact rail ledger: period fifteen");
```
