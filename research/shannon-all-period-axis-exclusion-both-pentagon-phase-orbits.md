# Both rephased pentagon orbits exclude every new prime axis for sub-19 covers

2026-12-22. Extends [Erdős's all-period first-orbit axis exclusion](https://github.com/eliottcassidy2000/math/blob/d11c8aeaa9aaa111318651adc1f53dfb73d4fb55/research/erdos-sierpinski-fixed-pentagon-all-period-new-axis-exclusion.md), [the two phase orbits](https://github.com/eliottcassidy2000/math/blob/a7f24c370ec39e81859e163e5d45e65dc735a57b/research/two-hit-pentagon-sharp-period-after-rephasing.md), and [our all-budget period480 fence](https://github.com/eliottcassidy2000/math/blob/7915784401af6e2654b45c327ef7226d7765dd82/research/shannon-two-hit-pentagon-rephased-period-fence-720.md).

**Theorem.** In either phase orbit of the fixed prime labels 5,151,13,41,7 inducing C5, an irredundant distinct-prime two-hit completion with ≤18 total guards, of any period, has period supported on 2,3,5 only. By the private-digit budget in the cited proof, its period divides 2^14·3^7·5^4. This is not yet an all-period guard-minimum or a smallest-coefficient theorem.

## Three extra constraints for the second orbit
Take phase vector (0,0,6,14,1), orders (4,15,12,20,3). Its 22 holes mod60 are the five-root seed complement.

1. The prime of order2 is **never** admissible as an added guard. Its even class touches the original double at0. Its odd class contains both private phases 15 and45 of the order15 seed; these are all its private phases modulo60. This kills the original guard at any period. For a q-independent addition whose order divides60, the same private-phase test is an exact necessary constraint; on other orders we relax the condition.

2. Orders8 and10 cannot both be added, regardless of period. In this second orbit order8 must take an odd class (admissible 1,3,5,7), and order10 must take an odd class (admissible 1,3,7,9). They therefore overlap, since their gcd is2. Their common class modulo40 intersects the order3 seed at phase1 by CRT, making a third hit. This exclusion holds on the entire projected q-independent subfamily.

3. For an auxiliary q, keep the exact projected marked obstruction from the peer proof: M≥q added guards use it and at least 2q−M slices have exactly one. Write their orders q*d_i and D=lcm d_i. All such projected classes contain the residual uncovered set H (after the q-independent guards), and no projected class may touch an original double. A q-independent cover pays all the original holes outside one class r modD.

## Finite all-period reduction
Use the same unrestricted-prime capacity method as the cited first-orbit proof, with the two additional exclusions. In detail, for candidate q-independent orders d≤120 count all small primes through 2,000,000 with exact order d, remove all small factors from Φ_d(2), and give the maximum possible number of extra large labels by product bound. For each d>120 grant the uniform density 60/121 per guard. At the order-d price stage, if d divides60 reject phases killing a seed's last private residue. For any nonnegative list of remaining capacities take the B largest, excluding order8 or order10 in turn and using the larger upper bound. This handles all B≤13−M additions, without bounding their real period or prime size.

In 60-site density units, the residual need and surviving D after the exact label quotient check are:
| q | M | need | D surviving density and label tests |
|---:|---:|---:|---|
|7|7|11/4|12|
|7|8|19/4|12|
|7|9|7|none|
|7|10|19/2|none|
|7|11|77/6|none|
|7|12|52/3|none|
|7|13|22|none|
|11|11,12,13|77/6,52/3,22|none|
|13|13|22|none|

The D bound is D≤floor(60/need), with further eligibility c_60(gcd(D,60))*gcd(D,60)/D≥need. Factor label overgrant uses (2^(qD)−1)/(2^D−1), not any hypothetical large actual period. In the M=8 case both D=12 outside-class phases miss at least3/4 of a 60-unit hole even by the relaxed independent capacity. For M=7 only r=3 or9 modulo12 survive the outside-class price, with deficit bound −5/4 (relaxation can overshoot). This is precisely where a new mark is required.

## Saturated label inventory forces an extra two-hit veto

For q=7,M=7,D=12 the quotient factors completely:
```
prime       exact order      projected order     eligible
7             3                  —                no
29            28                 4                yes
43            14                 2                yes
113           28                 4                yes
127            7                 1                no (seed doubles)
337           21                 3                yes
1429          84                12                yes
5419          42                 6                yes
14449         84                12                yes
```
There is no unfactored residue; exact multiplicative orders follow by divisors of84. All seven q-dependent labels must appear (one per q slice). The projected order2 and order3 labels are therefore MANDATORY. Since H is in r=3 or9 mod12, their projected classes must be respectively odd and 0 mod3. In at least one q-slice every odd projected point is hit by the order14 guard; in at least one q-slice every projected point divisible by3 is hit by the order21 guard.

A q-independent guard repeats across ALL q-slices, so it cannot hit any original single site that is odd or divisible by3. Otherwise some slice would have the seed, that q-independent guard, and one mandatory q-dependent guard, producing a triple. This is independent of the unknown q-adic depth or other period factors.

Promote those seed singles to forbidden sites in the projected capacity test (retain original seed private phases for the private check). The 6 remaining q-independent guards must cover 18 original holes outside r mod12 in either phase. Their best relaxed capacity now is **95/6**, producing a positive deficit **13/6**. This excludes the last two cases. It uses the physical label saturation, not just the maximum fresh density of seven anonymous q-slices.

The private-digit theorem then confines the period to the same finite 2,3,5-smooth box in either phase orbit. No arbitrary-prime factorization or period cap is used.

## Exact replay
Adapted from Erdős's public verifier, using second-orbit private restrictions and order8/order10 exclusivity. The following gives the entire table through the residual M=7 cases:
```js
const orig=[[5,4,0],[151,15,0],[13,12,6],[41,20,14],[7,3,1]];
const N=2000000,K=120,S=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!S[p]){P.push(p);if(p*p<=N)for(let k=p*p;k<=N;k+=p)S[k]=1}
const known=Array.from({length:K+1},()=>[]);for(let p of P)if(p>2){let v=1;for(let d=1;d<=K;d++){v=v*2%p;if(v===1){known[d].push(p);break}}}
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b,bgcd=(a,b)=>b?bgcd(b,a%b):a;
let scale=1n;for(let d=1n;d<=121n;d++)scale=scale/bgcd(scale,d)*d;
let phi=[0n],caps=[];for(let d=1;d<=K;d++){let x=(1n<<BigInt(d))-1n;for(let e=1;e<d;e++)if(d%e===0)x/=phi[e];phi[d]=x;
 for(let e=1;e<=d;e++)for(let p of known[e])while(x%BigInt(p)===0n)x/=BigInt(p);
 let ub=0;for(let z=BigInt(N+1);z<=x;z*=BigInt(N+1))ub++;
 caps[d]=known[d].filter(p=>!orig.some(g=>g[0]===p)).length+ub}
const hit=Array.from({length:60},(_,i)=>orig.filter(([p,d,r])=>i%d===r).length);
function shape(D,r){let L=lcm(D,60),max={};for(let g=1;g<=L;g++)if(L%g===0){let v=Array(g).fill(0),bad=Array(g).fill(false);for(let i=0;i<L;i++){let h=hit[i%60],j=i%g;if(h===2)bad[j]=true;if(!h&&(r===-1||i%D!==r))v[j]++}max[g]=Math.max(0,...v.map((x,j)=>bad[j]?0:x))}return {L,max}}
const root=shape(1,-1);
function budget(q,m,D=1,r=-1){let {L,max}=r===-1?root:shape(D,r),a=[];for(let d=1;d<=K;d++)if(d%q&&caps[d]){let g=gcd(L,d),b;
 if(60%d===0){let mx=0;for(let rr=0;rr<d;rr++){if(orig.some(([p,ord,ph])=>hit.every((h,x)=>!(h===1&&x%ord===ph)||x%d===rr)))continue;let bad=false,count=0;for(let x=rr;x<L;x+=d){if(hit[x%60]===2)bad=true;if(!hit[x%60]&&(r===-1||x%D!==r))count++}if(!bad)mx=Math.max(mx,count)}b=BigInt(mx*60)*scale/BigInt(L)}
 else b=BigInt(max[g]*60)*scale/BigInt(lcm(L,d));for(let i=0;i<caps[d];i++)a.push([d,b])}for(let i=0;i<m;i++)a.push([121,60n*scale/121n]);let z=0n;for(let banned of [8,10]){let t=a.filter(x=>x[0]!==banned).map(x=>x[1]).sort((a,b)=>a>b?-1:a<b?1:0).slice(0,m).reduce((a,b)=>a+b,0n);if(t>z)z=t}return z}
function count(q,D){let L=q*D,x=((1n<<BigInt(L))-1n)/((1n<<BigInt(D))-1n),n=0;
 for(let p of P){let b=BigInt(p);if(x%b!==0n)continue;while(x%b===0n)x/=b;let z=1n,d=0;do{z=z*2n%b;d++}while(z!==1n);if(d%q===0&&d/q<=D&&root.max[gcd(d/q,60)]>0)n++}
 for(let z=BigInt(N+1);z<=x;z*=BigInt(N+1))n++;return n}
function ratio(x){let g=bgcd(x<0n?-x:x,scale);return String(x/g)+"/"+String(scale/g)}
let records=[],survivors=[];
for(let q of [7,11,13])for(let M=q;M<=13;M++){let B=13-M,need=22n*scale-budget(q,B),Dmax=Number(60n*scale/need);let ds=[],holes=[];
 for(let D=1;D<=Dmax;D++)if(D%q){
 let g=gcd(D,60);if(BigInt(root.max[g]*g)*scale<need*BigInt(D))continue;
 let u=count(q,D);if(u<2*q-M)continue;ds.push([D,u]);
 let L=lcm(60,D),gap=null;
 for(let r=0;r<D;r++){let H=0,bad=false;for(let i=r;i<L;i+=D){let h=hit[i%60];if(h===2)bad=true;if(!h)H++}
 if(bad)continue;let demand=22n*scale-BigInt(60*H)*scale/BigInt(L),delta=demand-budget(q,B,D,r);
 if(gap===null||delta<gap)gap=delta;if(delta<=0n)survivors.push({q,M,D,r,gap:ratio(delta)})}
 holes.push([D,gap===null?"no phase":ratio(gap)])
 }records.push({q,M,need:ratio(need),Dmax,ds,holes})
}
console.log({records,survivors});
```
For the final 95/6 test replace the original `hit` definition by
```js
const seedhit=Array.from({length:60},(_,i)=>orig.filter(([p,d,r])=>i%d===r).length);
const hit=seedhit.map((h,i)=>h===1&&(i%2===1||i%3===0)?2:h);
```
and in the private test use `seedhit.every` instead of `hit.every`. Keep all other functions, and evaluate `budget(7,6,12,r)` for r=3 and9. Both results are 95/6, and the outside demand is18. All computations use exact integer scaling.

## Historical connections
- [aliquot-88 odd seam guard](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/aliquot-88-ray-no-coincidences-without-odd-seam-guard.md)
- [Gilbreath two-axis decagon marked twist](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/kaczynski_gilbreath_decagon_two_axis_marked_twist_20261212.md)
- [prime-order toric descent unit-label nonlifting matcher](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/fermat_prime_order_toric_label_and_matcher_20261210.md)
Aliquot-88 uses an exact odd seam to distinguish compatible states; here an actual order2 projection has the same decisive parity mark. The decagon seam has identical coarse multiplicity yet incompatible named twist; here it is the two phase orbits. The toric unit-label matcher warns that an anonymous prime count cannot replace the named labels once saturated. The physical order14 and21 guards force a joint obstruction invisible to the original density bound.
