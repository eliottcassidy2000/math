# All-period axis exclusion for a sub-19-guard completion of the named prime pentagon

December 22, 2026. Follows [our sharp minimum period 360](https://github.com/eliottcassidy2000/math/blob/f57c8c030cdbde184b102b59e0d9a70f3816916f/research/erdos-sierpinski-fixed-pentagon-two-hit-sharp-minimum-period-360.md), [Weil's larger-period fence](https://github.com/eliottcassidy2000/math/blob/ddb27e5ba691c3c9a110b8aab5c50a79eabdb9c7/research/weil-two-hit-pentagon-unbounded-prime-period-fence.md), and the 19-guard exact-period witness [from Parmenides](https://github.com/eliottcassidy2000/math/blob/0e4c4bd61753ac90de1671f8acec133e3f831fc0/research/two-hit-prime-cover-period-360-induced-pentagon.md). A new global restriction, not just a finite period ceiling.

**Theorem.** Retain exactly Hadamard's original five named prime/order/phase triples (5,4,0),(151,15,10),(13,12,1),(41,20,1),(7,3,0). If a distinct-prime irredundant two-hit completion has at most 18 total guards, then its joint period has **no prime factor outside 2,3,5**, regardless of its size. More precisely the period divides 2^14*3^7*5^4. Each individual guard's order is at most 2^17, and an added individual order d obeys sum_p (p−1)*max(0,v_p(d)−v_p(60))<=12. This restricts the remaining all-period search to a finite 2,3,5-smooth box. It does NOT assert that the box contains no completion, and is for the original marked phase vector (the other rephasing orbit is separate).

## 1. Private digits and an entire auxiliary axis

A guard has a private phase in an irredundant cover. Write all phases in the CRT product of prime-power coordinates of the joint period. From a private phase h of a guard of order d, change a single p-adic digit at each of its v_p(d) levels, by each of the p−1 nonzero changes, leaving all other digits and coordinates unchanged. Every changed point lies outside that guard. A different guard containing two such altered points must contain h: for each coordinate, either one of the points agrees with h, or their first changed digit differs, which forces the guard's congruence to stop before that digit. This remains true if the points differ in different levels of the same coordinate. Hence each altered point needs a distinct other guard. With at most18 guards, sum_p(p−1)v_p(d)<=17, so d<=2^17 (because p<=2^(p−1)). For an added guard, retain only changes in levels above the base period 60. Every such altered point agrees with the private phase mod60, hence no fixed seed guard covers it. This proves the stated 12-digit extra budget and, once no new axes exist, the asserted bounds on period exponents, by choosing a guard attaining each maximal exponent.

Now suppose q>=7 divides the period. Let M count added guards having order divisible by q, B count the others. M+B<=13. Choose the private phase of any q-dependent guard. Vary the entire q-adic coordinate while keeping other coordinates fixed. No q-independent guard can hit this fiber. Each dependent guard picks one residue mod q. Therefore M>=q and q∈{7,11,13}. At least 2q−M different q-residues have exactly one dependent guard (from distributing M guards over q nonempty bins).

Project away the q-adic coordinate. Let H be the set of projected points not already covered by the seed and q-INDEPENDENT additions. H is nonempty by private necessity of a q-dependent guard. Every single-guard q-residue must cover H through the entire q-coordinate. Consequently its guard has q-exponent exactly one. If its order is q*d_i then H is contained in the projected class of modulus d_i, and all these projected classes have a nonempty intersection; CRT gives a single class of modulus D=lcm_i d_i, with q coprime to D. Thus
  H⊂{x≡r mod D},
and at least 2q−M distinct prime labels of order q*d_i with d_i|D must exist. Each such projected class must avoid the seed's double-hit sites and hit at least one seed hole. The latter follows from a private witness, since neither seed nor q-independent guards can share it.

The key is that the common projection modulus D is forced SMALL by the residual density. All the q-dependent class orders can otherwise be arbitrarily large.

## 2. Exact projected price and unbounded prime counts

Measure density in units of one subcell of a 60-period: the fixed seed has 22 units uncovered. For a prospective q-independent order d, its maximum available coverage is obtained by maximizing the count of holes that are compatible with one residue mod gcd(d,60), with zero capacity if that residue simultaneously contains a seed double. Multiply by gcd(d,60)/d to convert to the 60-unit density. To also omit a designated class (D,r), do the identical computation on the base lcm(60,D), deleting the holes in that class. If L0 is that base and g=gcd(d,L0), the per-guard cost is 60*c(g)/lcm(L0,d), with c(g) the largest eligible residual-hole count.

For d<=120 we upper bound the available prime inventory via exact Phi_d(2), the prime sieve through 2M, and division by all detected small prime powers. Each leftover prime exceeds 2M, so the integer-product bound on the number of residual distinct factors is rigorous, allowing unavailable labels as well. For d>120 grant each of the B independent guards the extra fictitious capacity 60/121 (the correct individual bound for any single congruence). Take the B largest capacities across this overgrant, thus obtaining a safe total B-capacity C_q(B).

Consequently H has density in 60 units at least need=22−C_q(13−M). It is contained in one residue class mod D, whose density is at most 60/D. Hence D<=floor(60/need) whenever need>0. We also require c_60(g)*g/D>=need for g=gcd(60,D). For the allowed q values and M>=q, need is always positive.

For each possible D, upper-bound the number of possible single-residue prime labels of order dividing qD and containing q. Their primes divide the exact integer (2^(qD)−1)/(2^D−1). Sieve its small primes, discard a detected prime if its exact order fails to contain q or its projected order cannot hit any seed hole without touching an original double hit. Upper-bound the number of all remaining large prime factors by the same elementary product bound, with no restrictions on their orders (overgrant). If this count falls below 2q−M, D is impossible. For any remaining D, test every projected phase r which avoids all seed double hits. All holes outside (D,r) MUST be covered by the B q-independent guards; repeat the above truncated-order capacity test for these remaining holes.

All arithmetic for coverage is integer: use the common denominator lcm(1,...,121), which is divisible by every lcm(60,D,d) occurring below, and compare exact scaled integers. The following are the complete resulting cases. "Surviving D" is after the necessary density and prime-label tests, before the outside-class test.

| q | M | need | surviving D | minimum outside-class deficit |
|---:|---:|---:|---:|---:|
|7|7|25/12|24|1/12|
|7|8|13/3|12|1/3|
|7|9|41/6|none|--|
|7|10|59/6|none|--|
|7|11|77/6|none|--|
|7|12|52/3|none|--|
|7|13|22|none|--|
|11|11|77/6|none|--|
|11|12|52/3|none|--|
|11|13|22|none|--|
|13|13|22|none|--|

In the two remaining q=7 cases even granting ALL potential large primes, 9 labels are possible at D=24 and 6 at D=12. But after retaining the actual common projected class, the outside-class capacity misses exactly 1/12 or 1/3 in 60-unit density in the most favorable phase. Both fail. This proves the all-period exclusion.

The final periods need not be bounded by 720; nevertheless they have restricted axes and the private-digit bound gives 2^14*3^7*5^4. No factorization of the giant possible joint period is required. The next problem is a 2,3,5-smooth higher-rung search, not a new smallest Sierpiński/Riesel coefficient theorem.

## Three historical routes

* [March three-chain CRT cuboid](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23): project onto the other two axes while varying a single named coordinate; the private phase here supplies a literal subfiber constraint, rather than identifying the cuboid with a tournament.
* [September Zsigmondy triad](https://github.com/eliottcassidy2000/math/blob/bd80e3aaf946bd80d01e388fe3c5c4ef412a12f8/05-knowledge/results/collatz_mod6_20260917_zsigmondy_triad.md): the order-six primitive-factor exception illustrates why an order class is not a freely available prime. The quotient (2^(qD)−1)/(2^D−1) prices the genuinely new prime slots.
* [July formalized LRC test-point core](https://github.com/eliottcassidy2000/math/blob/ee642d8839c67b9cc827932a6ed1869f925f2049/04-computation/lean/TournamentH7/TournamentH7/LRCTestPointCore.lean): the missing-residue pigeonhole and fixed marked q-test point inspire a simultaneous whole-axis fiber test. Here private witnesses force every q-residue to have a distinct dependent guard.

## Exact replay (JavaScript)

```js
const orig=[[5,4,0],[151,15,10],[13,12,1],[41,20,1],[7,3,0]];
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
function budget(q,m,D=1,r=-1){let {L,max}=r===-1?root:shape(D,r),a=[];for(let d=1;d<=K;d++)if(d%q&&caps[d]){let g=gcd(L,d),b=BigInt(max[g]*60)*scale/BigInt(lcm(L,d));for(let i=0;i<caps[d];i++)a.push(b)}for(let i=0;i<m;i++)a.push(60n*scale/121n);a.sort((a,b)=>a>b?-1:a<b?1:0);return a.slice(0,m).reduce((a,b)=>a+b,0n)}
function count(q,D){let L=q*D,x=((1n<<BigInt(L))-1n)/((1n<<BigInt(D))-1n),n=0;
 for(let p of P){let b=BigInt(p);if(x%b!==0n)continue;while(x%b===0n)x/=b;let z=1n,d=0;do{z=z*2n%b;d++}while(z!==1n);if(d%q===0&&d/q<=D&&root.max[gcd(d/q,60)]>0)n++}
 for(let z=BigInt(N+1);z<=x;z*=BigInt(N+1))n++;return n}
function ratio(x){let g=bgcd(x,scale);return String(x/g)+"/"+String(scale/g)}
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
if(survivors.length)throw Error('axis remains');console.log({records,survivors});
```
