# All-quota weighted hole dual: nine exact smooth pentagon exclusions

2026-12-22 · weil. Combine [Shannon's pairwise Hall-stock cap](https://github.com/eliottcassidy2000/math/blob/bd02443f0f28c91b3991cf7bc2b47ee7408a8824/research/shannon-two-hit-pentagon-smooth-hall-pair-capacity-pruning.md) with [the weighted period fence](https://github.com/eliottcassidy2000/math/blob/ddb27e5ba691c3c9a110b8aab5c50a79eabdb9c7/research/weil-two-hit-pentagon-unbounded-prime-period-fence.md) and [Heraclitus's weighted Hall examples](https://github.com/eliottcassidy2000/math/blob/8ae87bcef57fa44c089e7335ab9b6b1c2eea6507/research/heraclitus-sierpinski-weighted-hole-hall-duals-exclude-960-1620.md). One certificate can charge ALL suffix quotas simultaneously, together with individually named holes. No need to enumerate 2^k membership classes for k quotas. Nine of the 43 pairs surviving Shannon's pairwise test are excluded by this strengthening. Riemann's subsequent projected phase branching and Heraclitus's independent latter proof intersect these exclusions; this is an independent reusable certificate rather than claiming nine additional exits after those newer results.

We consider only the exact two affine orbits of the five fixed primes and the 13-added-guard budget. No assertion about arbitrary seed or arbitrary coefficient minimum.

## 1. Exact combined certificate

For a host period L, original overlap holes H in Z/60, admissible phase projection r modulo g=gcd(d,60) of a guard of order d, let its hole contribution vector
    a_(d,r)(h) = [h≡r mod g] * L/lcm(60,d).
Discard r if it touches any original double, or (when d|60) destroys an original guard's entire private fiber. Each guard consumes one of at most c_d unused prime labels (unrestricted BigInt cyclotomic overgrants).

For each Hall digit-suffix quota q let N_q be its order-neighborhood and r_q its required number of added guards. The quotas in Shannon's note follow from the matching-autarky proof of minimal unsatisfiability; for selected suffix minimum p^l its contribution is (p−1)(v_p(L)−l+1). The original guards meeting that union are deducted once.

Choose any nonnegative INTEGER prices w_h, lambda_q, common positive integer scale S. Set
    U(d) = max over legal r of { sum_h w_h a_(d,r)(h) + sum_(q:d∈N_q) lambda_q }
    z_d = max(0,U(d)−S).
(If no legal class hits any hole, U=0: each added guard must cover a private hole in an irredundant completion.) All individual selected guards are bounded by S+z_d; sum and respect label caps. Covering every hole and meeting every quota requires
    D = (L/60) sum_h w_h + sum_q lambda_q r_q <= S*B+sum_d c_d z_d.
Thus D−sum_d c_d z_d >13S is an exact impossibility certificate. No numerical optimizer is trusted: we may propose prices from a relaxed linear program, then verify the displayed integer inequality from scratch. For orbit two the mutually incompatible orders8 and10 are handled by separate upper certificates under each ban, as in Shannon.

## 2. Results

The following lower bounds on number of additions are conservative integer ratios D−sum c_d z_d divided by 100000. All exceed 13 (both branches in the second orbit), even though the earlier pairwise unweighted test passed.

| orbit | L | no ban / ban8 | ban10 |
|---:|---:|---:|---:|
|1|960|13.15368|—|
|1|1620|13.50008|—|
|1|5400|13.00794|—|
|1|9720|13.10064|—|
|1|23040|13.00534|—|
|2|900|13.16642|14.20000|
|2|2700|13.06026|14.53328|
|2|9720|13.81044|13.01486|
|2|23040|13.40138|13.01795|

The initial Shannon list of 43 pairs thus reduces to 34 by all-quota weighted prices alone. In particular 960 and1620 are closed independently of phase branching. Together with the subsequent reported projected cuts, the fixed five-label question has at most 24 pairs still live at this snapshot. The numbers are verified bounds, not a claim to be the optimal linear-program dual value.

## 3. Certificate data and independent verifier

All nonzero prices are stored explicitly below, with scale100000. The integer verification checks every hole label and every quota from the actual suffix exponents, rather than trusting a precomputed required count. It recomputes every capacity from the complete smooth order universe and small-factor overgrants, and every possible projected class. This is the reproducible proof, independent of the exploratory simplex routine.

```js
const records=[{"o":0,"L":960,"bnds":[{"ban":0,"exact":1315368,"cert":{"holes":[[2,6731],[5,3846],[6,6731],[9,5769],[14,6731],[17,3846],[18,6731],[21,6731],[23,6731],[26,5769],[29,6731],[33,5769],[35,6731],[38,4808],[41,5769],[42,5769],[47,6731],[53,3846],[54,4808],[57,5769],[59,3846]],"quotas":[[2,[64],48077],[3,[32],3846]],"scale":100000}}]},{"o":0,"L":1620,"bnds":[{"ban":0,"exact":1350008,"cert":{"holes":[[2,2778],[5,2778],[6,2778],[9,2778],[14,2778],[18,2778],[21,2778],[26,2778],[33,2778],[42,2778],[54,2778],[57,2778]],"quotas":[[3,[81],22222],[5,[27],41667],[7,[27,5],25000]],"scale":100000}}]},{"o":0,"L":5400,"bnds":[{"ban":0,"exact":1300794,"cert":{"holes":[[2,556],[6,556],[9,556],[18,556],[21,556],[33,556],[35,556],[38,556],[41,556],[42,556],[47,556],[53,556],[54,556],[57,556],[59,556]],"quotas":[[5,[25],8889],[7,[5],11111],[3,[27],17778],[7,[27,25],4444],[9,[27,5],38889],[9,[9,25],16667]],"scale":100000}}]},{"o":0,"L":9720,"bnds":[{"ban":0,"exact":1310064,"cert":{"holes":[[2,357],[5,164],[6,357],[9,318],[18,357],[21,357],[23,231],[29,39],[33,125],[35,193],[41,154],[42,154],[47,125],[54,164],[57,231]],"quotas":[[3,[243],5054],[5,[81],2054],[9,[27,5],42188],[9,[9],31771],[6,[8,81],8941],[8,[8,27],7465]],"scale":100000}}]},{"o":0,"L":23040,"bnds":[{"ban":0,"exact":1300534,"cert":{"holes":[[2,170],[6,170],[9,170],[18,170],[21,170],[23,129],[33,41],[35,170],[41,138],[42,125],[47,63],[57,107]],"quotas":[[3,[5],318],[3,[9],752],[5,[9,5],664],[2,[512],170],[4,[512,5],318],[4,[512,9],1417],[3,[256],340],[5,[256,5],637],[5,[256,9],2834],[4,[128],7621],[5,[64],15242],[8,[32,9],30484],[9,[16,5],32804],[8,[8],6227]],"scale":100000}}]},{"o":1,"L":900,"bnds":[{"ban":8,"exact":1316642,"cert":{"holes":[[2,6667],[3,6667],[5,6667],[9,6667],[11,6667],[17,6667],[21,6667],[23,6667],[26,6667],[27,6667],[29,6667],[33,6667],[35,6667],[38,6667],[39,6667],[41,3333],[47,3333],[50,6667],[51,6667],[53,3333],[57,6667],[59,3333]],"quotas":[[5,[25],60000]],"scale":100000}},{"ban":10,"exact":1420000,"cert":{"holes":[[2,5000],[3,5000],[5,5000],[9,5000],[11,5000],[17,5000],[21,5000],[23,5000],[26,5000],[27,5000],[29,5000],[33,5000],[35,5000],[38,5000],[39,5000],[41,5000],[47,5000],[50,5000],[51,5000],[57,5000]],"quotas":[[5,[25],30000],[7,[5],25000]],"scale":100000}}]},{"o":1,"L":2700,"bnds":[{"ban":8,"exact":1306026,"cert":{"holes":[[2,1818],[3,1818],[5,1818],[9,1818],[11,1818],[17,1818],[21,1818],[23,1818],[26,1818],[27,1818],[29,1818],[33,606],[35,606],[38,1818],[39,606],[50,1212],[51,606],[57,606]],"quotas":[[5,[25],44848],[3,[27],29091],[7,[27,25],4242],[9,[27,5],18182]],"scale":100000}},{"ban":10,"exact":1453328,"cert":{"holes":[[2,1667],[3,1667],[5,1667],[9,1667],[11,1667],[17,1667],[21,1667],[23,1667],[26,1667],[27,1667],[29,1667],[33,1667],[35,1667],[38,1667],[39,1667],[41,1667],[47,1667],[50,1667],[51,1667],[57,1667]],"quotas":[[5,[25],21667],[7,[27,25],8333],[9,[27,5],25000]],"scale":100000}}]},{"o":1,"L":9720,"bnds":[{"ban":8,"exact":1381044,"cert":{"holes":[[2,477],[3,477],[5,463],[9,477],[11,477],[17,245],[21,477],[23,218],[26,477],[27,477],[29,449],[33,449],[35,463],[38,477],[39,449],[41,218],[47,449],[50,422],[51,449],[53,477],[57,449],[59,245]],"quotas":[[3,[5],8416],[3,[243],21565],[5,[243,5],657],[7,[27],52959],[2,[8],2219],[10,[8,27,5],13708]],"scale":100000}},{"ban":10,"exact":1301486,"cert":{"holes":[[2,270],[3,270],[5,270],[9,270],[11,270],[17,270],[21,270],[23,116],[26,270],[27,270],[29,116],[33,116],[35,116],[38,270],[39,116],[41,116],[47,116],[50,270],[51,116],[57,116],[59,154]],"quotas":[[3,[5],810],[3,[243],2160],[5,[81],6481],[7,[27],14005],[9,[27,5],47106],[9,[9],8333],[11,[9,5],8333],[2,[8],4167],[4,[8,243],8333]],"scale":100000}}]},{"o":1,"L":23040,"bnds":[{"ban":8,"exact":1340138,"cert":{"holes":[[2,99],[3,227],[5,163],[9,163],[11,66],[17,66],[21,227],[23,195],[26,227],[27,163],[29,227],[33,163],[35,227],[38,227],[39,227],[41,227],[47,227],[50,227],[51,163],[53,98],[57,227],[59,66]],"quotas":[[3,[5],3323],[2,[512],4687],[5,[256,5],9375],[4,[128],18750],[5,[64],37500],[6,[32],25000]],"scale":100000}},{"ban":10,"exact":1301795,"cert":{"holes":[[2,122],[3,122],[5,122],[9,122],[11,88],[21,122],[23,88],[26,122],[27,122],[29,88],[33,55],[35,55],[38,122],[39,55],[41,88],[47,88],[50,122],[51,55],[53,55],[57,55],[59,34]],"quotas":[[3,[5],365],[3,[9],508],[5,[9,5],1121],[2,[512],487],[4,[512,9],1629],[3,[256],4231],[4,[128],8463],[5,[64],16926],[6,[32],7927],[8,[32,5],25925],[9,[16,5],25825],[10,[8,9],6472]],"scale":100000}}]}];
const periods=[];for(let a=0;a<=9;a++)for(let b=0;a+2*b<=9;b++)for(let c=0;a+2*b+4*c<=9;c++)periods.push({a,b,c,L:60*2**a*3**b*5**c});
let DS=new Set;for(let {a,b,c} of periods)for(let i=0;i<=a+2;i++)for(let j=0;j<=b+1;j++)for(let k=0;k<=c+1;k++)DS.add(2**i*3**j*5**k);let ds=[...DS].sort((a,b)=>a-b),N=2000000,is=new Uint8Array(N+1),bank={};
function pow(a,e,m){let r=1;while(e){if(e%2)r=r*a%m;a=a*a%m;e=Math.floor(e/2)}return r}
for(let p=2;p<=N;p++)if(!is[p]){if(p*p<=N)for(let i=p*p;i<=N;i+=p)is[i]=1;if(p===2)continue;let z=p-1,d=1;for(let q of [2,3,5])while(z%q===0){z/=q;d*=q}if(pow(2,d,p)!==1)continue;for(let q of [2,3,5])while(d%q===0&&pow(2,d/q,p)===1)d/=q;if(DS.has(d))(bank[d]??=[]).push(p)}
let phi={},caps={};for(let d of ds){let x=(1n<<BigInt(d))-1n;for(let e of ds){if(e>=d)break;if(d%e===0)x/=phi[e];}phi[d]=x;for(let p of [...(bank[d]??[]),3,5])while(x%BigInt(p)===0n)x/=BigInt(p);let lo=0,hi=Math.floor(d/20)+1;while(lo+1<hi){let m=Math.floor((lo+hi)/2);if(2000001n**BigInt(m)<=x)lo=m;else hi=m}caps[d]=(bank[d]?.length??0)+lo}
const base=[4,15,12,20,3],phs=[[0,0,3,11,1],[0,0,6,14,1]],gcd=(a,b)=>b?gcd(b,a%b):a;
for(let d of base)caps[d]--;
const val=(d,p)=>{let e=0;while(d%p===0){d/=p;e++}return e};
for(let {o,L,bnds} of records){
 let hit=Array.from({length:60},(_,i)=>base.filter((d,j)=>i%d===phs[o][j]).length);
 let priv=base.map((d,j)=>hit.map((h,i)=>h===1&&i%d===phs[o][j]?i:-1).filter(i=>i>=0));
 if(o===1&&bnds.map(x=>x.ban).sort((a,b)=>a-b).join()!=="8,10")throw Error("ban");
 for(let {ban,cert:C,exact} of bnds){
  let scale=BigInt(C.scale),W=Array(60).fill(0n);
  for(let [i,w] of C.holes){if(hit[i]!==0||!Number.isSafeInteger(w)||w<0)throw Error("hole");W[i]=BigInt(w)}
  let D=W.reduce((a,b)=>a+b,0n)*BigInt(L/60);
  for(let [r,divs,w] of C.quotas){
   let count=1,seen=[];
   for(let f of divs){let p=[2,3,5].find(p=>f%p===0);if(!p||f!==p**val(f,p)||L%f||seen.includes(p))throw Error("quota");seen.push(p);count+=(p-1)*(val(L,p)-val(f,p)+1)}
   count-=base.filter(d=>divs.some(f=>d%f===0)).length;
   if(count!==r||w<0)throw Error("quota count");D+=BigInt(r)*BigInt(w)
  }
  let over=0n;
  for(let d of ds)if(L%d===0&&caps[d]>0&&d!==ban){
   let g=gcd(60,d),m=L/(60*d/g),max=0n;
   for(let r=0;r<g;r++){
    if(60%d===0&&priv.some(a=>a.every(x=>x%d===r)))continue;
    if(hit.some((h,x)=>h===2&&x%g===r))continue;
    if(!hit.some((h,i)=>h===0&&i%g===r))continue;
    let w=0n;for(let i=r;i<60;i+=g)w+=W[i];w*=BigInt(m);
    for(let [q,divs,v] of C.quotas)if(divs.some(f=>d%f===0))w+=BigInt(v);
    if(w>max)max=w
   }
   if(max>scale)over+=(max-scale)*BigInt(Math.min(13,caps[d]))
  }
  if(D-over!==BigInt(exact)||D-over<=13n*scale)throw Error("certificate");
  console.log(o,L,ban,String(D),String(over),exact)
 }
}
```

## 4. Three fresh archive bridges

- [Six-comb weighted seam drift](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/01-canon/theorems/THM-1199-six-comb-weighted-seam-drift.md): exact integer prices for individual physical pieces can be stronger than uniform capacity; here the actual hole and compulsory suffix both receive a price.
- [Wide Witt mark banks dual product](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/research/project11-witt-wide-mark-banks-dual-product-stopping.md): the precise named probe bank matters, not just how many powers it contains. Here ALL quota memberships feed one guard's score before its capacity is charged.
- [Table-free Roth nine-slip threshold](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/research/roth-dyadic-moment-decoder-table-free-nine-slip-threshold_20261215.md): equality in the projected parity constraints requires the actual mixed-count residue; this is the analogy for keeping the full suffix constraint rather than only its marginal stock.

The next target is to apply these linear certificates after small-order phase choices, so the same combined score sees both the depleted stock and the revised physical holes. No claim of unrestricted all-period minimality has been made.
