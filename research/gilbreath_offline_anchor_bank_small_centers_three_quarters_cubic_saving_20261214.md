# Small repeated centers enlarge the cubic-scale saving in a universal factor bank

**Proved for the universal offline proper-GCD model.** Fix a wheel cutoff y. Let m count eligible primes in (y,√X] and h count those in (y,X^(1/3)]. For any fixed 0<α<3/4, for sufficiently large X there is a bank of size ceil(2(m−s)/3), where s is the largest even integer ≤αh. Hence the saving relative to the original two-thirds construction is at least (1/2−o(1))h in the limiting coefficient sense. More precisely, the liminf of (ceil(2m/3)−optimum)/h is at least 1/2. This improves the permissible α<(81/256)^(1/3) in [Shannon's crossed triple construction](https://github.com/eliottcassidy2000/math/blob/1d92073f51419f6d5c48ca9ad80ca5b5f2d71b34/research/gilbreath_anchor_bank_cubic_scale_offline_savings_20261214.md), without claiming the optimal second-order coefficient. The two-cohort refinement below raises the coefficient to about 0.5108.

## Preserve the code, change which role gets the smaller prime

The [exact incidence model](https://github.com/eliottcassidy2000/math/blob/4f165e6c8f10342b267d48006d5c7c69a9d0beb2/research/gilbreath_optimal_online_anchor_banks_and_multiplicative_codes_20261214.md) requires a distinct, nonzero support for each eligible prime up to √X. Those supports and the anchor product cap suffice for all wheel-surviving composites ≤X. In the original three-prime block the middle prime is used in two rows, while the leaves are used once. Since the repeated role is the more expensive one, first split out a bank of small centers rather than grouping consecutive primes.

Write the eligible primes in increasing order. Withhold the first s primes to receive new two-bit words. Among the next 3s primes, let the first s be centers c_i and the last 2s be leaves l_j. Give center i the two rows c_i l_(2i) and c_i l_(2i+1), with zero-based i within these lists. For each pair of adjacent centers (i,i+1) with i even, put the i-th largest withheld prime (starting at i=0) into the first row of each center, and the next withheld prime into the second row of each. Each new prime has a two-bit word meeting two different center blocks. Thus no new word equals an original center word or leaf word. Different withheld primes have different pairs of rows, and the old words are unchanged. Group all remaining primes into ordinary triples and use singleton rows for any leftover primes. Exactly 2s rows handle the 4s affected primes; the remaining rows give a total of ceil(2(m−s)/3).

## The product test

Put T=X^(1/3). The prime number theorem gives r_j/T=j/h+o(1) uniformly for rough prime ranks j≤C h with fixed C and fixed y. One way to see uniformity is to use π(vT)/h→v on a finite mesh of positive v, then squeeze by monotonicity, including near v=0. At attachment position j with u=j/h, all three normalized factors are bounded by
```
α−u+o(1),    α+u+o(1),    2α+2u+o(1).
```
The cross to the adjacent center changes only O(1) indices. The product profile is 2(α−u)(α+u)^2 on 0≤u≤α. Its maximum, at u=α/3, is (64/27)α^3. This is strictly below 1 whenever α<3/4. All untouched rows have at most two eligible primes each ≤√X, so those products are already ≤X. The s rows to prepare exist asymptotically because h=o(m). The proof permits any fixed α just below 3/4, giving the claimed liminf.

For X=10^8 and y=2, split centers give **776** anchors, compared with 780 in the earlier crossed layout and 819 in unmodified triples. At X=10^9, the replay gives 2,184 versus 2,192 in ordinary consecutive crossed triples with the same even-withholding convention. These are constructions, not finite optimality claims. The [52-anchor pre-corridor matching](https://github.com/eliottcassidy2000/abstract-structures/blob/f6e015c505701aca7b51b3423926eca3f37ea913/cards/marked-ray-escape/gilbreath-pre-corridor-anchor-collision-matching.md) requires no pair separation because its anchors precede every target; neither its smaller number nor the chronological lower bound compares directly to this offline whole-range model. The [actual hot blind fixture](https://github.com/eliottcassidy2000/math/blob/50bfa267cf8a5ae603ec31ea0fe3c19c0fc98299/research/gilbreath_polynomial_prime_rank_factor_bank_obstruction_20261214.md) is a different kind of result: this bank would certify composites if asked, but says nothing about which trial gap the old-fold rule selects or what the actual next prime does.

## Two cohorts improve the constant again

Measure position in units of the withheld count s, so 0≤u≤1 and the cutoff factor α³ is common to all products. Split the first 3s nonwithheld primes into two consecutive cohorts in proportions 5/6 and 1/6. Give each cohort one center per withheld prime assigned to it and two leaves per center, with the centers consuming its smallest primes. Use an even first-cohort size so no crossing pair straddles the cohorts. The two scaled product profiles are then
```
(1−u)(1+u)(11/6+2u),       0≤u≤5/6;
(1−u)(8/3+u)(2+2u),        5/6≤u≤1.
```
The second is decreasing in its sector and starts at 77/36. The first has its unique maximum at u_*=(√553−11)/36, from 2−(11/3)u−6u²=0. Its value K=(1−u_*²)(11/6+2u_*) exceeds 77/36 (already evaluate at u=1/3). Numerically K≈2.223021388. Thus the two-cohort construction accepts every fixed α<K^(−1/3)≈0.766217593 and gives a saving coefficient at least (2/3)K^(−1/3)≈0.510811729. This improves the single-cohort value 1/2. At X=10^8 it gives 775 anchors, and at X=10^9 it gives 2,183. No global optimality of the two cohorts or the code is asserted.

## Historical connections and replay

- [Prime half-twist classification](https://github.com/eliottcassidy2000/math/blob/db7e20ee143ad97e27af8d4a44af014957e62800/01-canon/theorems/THM-3421-prime-half-twist-rank-seven-classification.md): literal masks must preserve a cover property that scalar rank misses. Here labels must preserve distinct incidence words, not just total multiplicity.
- [Ramified tournament bank recurrence](https://github.com/eliottcassidy2000/math/blob/5b210080cb0ae1d466639cc54b71a2c7faa6cbe4/05-knowledge/results/session111_scale_connections_20261030/README.md): independent blocks and their shared mark are tracked separately. Here the crossed row pair bridges two blocks but is still marked separately from each repeated center's word; no Frobenius action is needed or asserted.
- [Six-colour port extension](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/05-knowledge/results/six_colour_core_doubling_20261012.md): the port relation survives a structural modification. Here old incidence is held literally fixed while the new labels and product capacity change; color relations do not transfer.

The replay checks all prime support signatures and product caps at the stated finite scales. It tests the best size reached by descending even s within each explicit scheme, not unrestricted bank optimization.

```js

function verify(p,rows,X){
 const w=new Map(p.map(x=>[x,[]]));
 rows.forEach((a,i)=>{
  const n=a.reduce((x,y)=>x*y,1);
  if(n>X||new Set(a).size!==a.length)throw Error("product");
  for(let x of a)w.get(x).push(i);
 });
 const signs=new Set;
 for(const q of p){let a=w.get(q);if(!a.length||signs.has(a.join()))throw Error("code");signs.add(a.join());}
}
function build(p,s,split){
 const R=p.slice(s),rows=[];
 if(s%2||R.length<3*s)return null;
 for(let j=0;j<s;j+=2){
  const blocks=[];
  for(const i of [j,j+1]){
   if(split){const cut=2*Math.floor(5*s/12),start=split===2&&i>=cut?cut:0,end=split===2&&i<cut?cut:s,off=3*start,local=i-start,center=R[off+local],x=R[off+(end-start)+2*local],y=R[off+(end-start)+2*local+1];blocks.push([center,x],[center,y]);}
   else{const [x,c,y]=R.slice(3*i,3*i+3);blocks.push([x,c],[c,y]);}
  }
  rows.push([...blocks[0],p[s-1-j]],[...blocks[2],p[s-1-j]],
            [...blocks[1],p[s-2-j]],[...blocks[3],p[s-2-j]]);
 }
 for(let j=3*s;j<R.length;){
  if(j+2<R.length){rows.push([R[j],R[j+1]],[R[j+1],R[j+2]]);j+=3;}
  else rows.push([R[j++]]);
 }
 return rows;
}
function run(X,y){
 const p=[];for(let x=2;x*x<=X;x++){
  let q=true;for(let j=2;j*j<=x;j++)if(x%j===0){q=false;break;}
  if(x>y&&q)p.push(x);
 }
 const h=p.filter(x=>x*x*x<=X).length, describe=(s,a)=>({s,rows:a.length,max:Math.max(...a.map(x=>x.reduce((a,b)=>a*b,1)))});
 const opt=(style,cap)=>{
  for(let s=2*Math.floor(cap/2);s>=0;s-=2){
   const a=build(p,s,style);
   if(a&&a.every(z=>z.reduce((a,b)=>a*b,1)<=X)){verify(p,a,X);return describe(s,a);}
  }
 };
 return {X,y,m:p.length,h,old:opt(false,h),split:opt(true,h),twoCohorts:opt(2,h)};
}
const data=[10000,100000,1000000,10000000,100000000,1000000000].map(X=>run(X,2));console.log(JSON.stringify(data));

```
