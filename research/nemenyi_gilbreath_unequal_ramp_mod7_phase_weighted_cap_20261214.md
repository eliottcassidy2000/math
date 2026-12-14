# The mod-7 veto removes 3/14 of the unequal-ramp norm mass

For the [two unit-floor mountains with unequal peaks](https://github.com/eliottcassidy2000/math/blob/335fb2ce43400936594d5133d6ca2d52fba1121e/research/hardy_gilbreath_four_unequal_ramps_uniform_near_double_cap_20261214.md), assume the norm condition b²+c²−z²=1, peaks b≥c, and append the full gap 10 as in that construction. If the word is admissible and both peaks are sufficiently large, its imbalance h=b−c cannot lie in **±1 mod 7**. No other prime excludes an imbalance class in the projection of its individual completed-chart test. This last assertion is local: for each prime there is some pair of peak residues, not necessarily one integral pair simultaneously satisfying all tests.

Combining the veto with [Riemann's phase-weighted norm mean](https://github.com/eliottcassidy2000/math/blob/35ab5c14620312ab180577b224f6192d301a4298/research/gilbreath_unequal_ramp_ramified_norm_mean_and_cap_constant_20261214.md) improves the upper bound for the number of distinct even caps of deficit at most D in the dyadic cap band to
```
(11 C / 168) D² log D + O(D²),     C = L(1,χ₈)/ζ(2).
```
This is about 0.0248073253 times D² log D. The earlier unmarked constant was C/12. The veto removes 2/7 of the classes but only **3/14 of their weighted mass**, because neither removed class is a split root class.

## Completed charts and replay

Write Sq for squares including zero. After translation, the four completed images are the two translates of i(i+1) by 0 and 2b²−2, and the two translates of i−i² by 2b² and 2(b²+c²)−2. Include the final offset 2(b²+c²)+8. At any fixed modulus p these are the actual sets for sufficiently long ramps: an interval of p consecutive values in each quadratic parametrization traverses all its residues. A candidate pair must also have b²+c²−1 in Sq. At 7 the numbers of surviving ordered residue pairs by h are (2,0,3,2,2,3,0). The replay checks the projection through 1024. At larger odd primes the [same norm argument and character bound](https://github.com/eliottcassidy2000/math/blob/335fb2ce43400936594d5133d6ca2d52fba1121e/research/hardy_gilbreath_four_unequal_ramps_uniform_near_double_cap_20261214.md) guarantee a hole even in the completed charts plus the append. There is a norm-compatible residue pair for each h before testing the charts: substituting b=c+h gives z²−2(c+h/2)²=h²/2−1. This conic has a solution over every odd finite field; for nonsquare 2 it is surjectivity of the norm from the quadratic extension (including zero), and for square 2 it factors and is immediate. Parity presents no wheel restriction.

For M=14 the remaining classes have total weight 11 across the two parities: the two deleted mod-7 classes each had weight 3/4 in each parity. Thus retain 11/14 of the leading term in the imbalance sum and in its weighted integral used to count caps. For N≤B/2≤2N and D≤N/2 the eligible peaks grow with N, so the mod-7 completed images are valid. This is stronger than assuming uniformity of h, but remains an upper bound, not a cap asymptotic or a claim about a consecutive-prime run.

The atlas's [Pell norm chart separation](https://github.com/eliottcassidy2000/abstract-structures/blob/465b27686de6a130f88fd488e9bf475b74e473be/abstract-concepts/pell-norm-separation-of-opposed-quadratic-charts.md) retains the signed norm; the complementary [height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/height-volume-envelope) tells us to integrate the surviving weighted phases rather than charging each potential cap equally.

```js

function phase(p){
 const mod=x=>(x%p+p)%p, sq=Array.from({length:p},(_,i)=>i*i%p), Q=new Set(sq), m=(1n<<BigInt(p))-1n;
 const bit=i=>1n<<BigInt(mod(i));
 const plus=sq.reduce((n,x,i)=>n|bit(x+i),0n), minus=sq.reduce((n,x,i)=>n|bit(i-x),0n);
 const rot=(x,k)=>{k=BigInt(mod(k));return ((x<<k)|(x>>(BigInt(p)-k)))&m;};
 const test=Array(p).fill(0), allowed=[];
 const plusShift=sq.map(x=>rot(plus,2*x-2)), minusShift=sq.map(x=>rot(minus,2*x)), hot=Array.from({length:p},(_,i)=>bit(2*i+8));
 for(let h=0;h<p;h++)for(let b=0;b<p;b++){
  const prefix=plus|minusShift[b]|plusShift[b];
  const c=mod(b-h);
   const k=mod(sq[b]+sq[c]);if(!Q.has(mod(k-1)))continue;
   if((prefix|rot(minus,2*k-2)|hot[k])===m)continue;
   test[h]++;allowed.push([b,c]);break;
 }
 return {p,test,allowed};
}

const P=[];
for(let p=2;p<=1024;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const veto=[];
for(const p of P.slice(1)){
 const a=phase(p);
 if(a.test.some(x=>!x))veto.push([p,a.test.flatMap((x,i)=>x?[]:[i])]);
}
if(JSON.stringify(veto)!=="[[7,[1,6]]]")throw Error("projection");

function allPairs(p){
 const mod=x=>(x%p+p)%p, sq=Array.from({length:p},(_,i)=>i*i%p), Q=new Set(sq), m=(1n<<BigInt(p))-1n;
 const bit=i=>1n<<BigInt(mod(i));
 const plus=sq.reduce((n,x,i)=>n|bit(x+i),0n), minus=sq.reduce((n,x,i)=>n|bit(i-x),0n);
 const rot=(x,k)=>{k=BigInt(mod(k));return ((x<<k)|(x>>(BigInt(p)-k)))&m;};
 const test=Array(p).fill(0), allowed=[];
 const plusShift=sq.map(x=>rot(plus,2*x-2)), minusShift=sq.map(x=>rot(minus,2*x)), hot=Array.from({length:p},(_,i)=>bit(2*i+8));
 for(let b=0;b<p;b++){
  const prefix=plus|minusShift[b]|plusShift[b];
  for(let c=0;c<p;c++){
   const k=mod(sq[b]+sq[c]);if(!Q.has(mod(k-1)))continue;
   if((prefix|rot(minus,2*k-2)|hot[k])===m)continue;
   test[mod(b-c)]++;allowed.push([b,c]);
  }
 }
 return {p,test,allowed};
}

if(allPairs(7).test.join()!=="2,0,3,2,2,3,0")throw Error("mod 7 census");
console.log(veto);
```
