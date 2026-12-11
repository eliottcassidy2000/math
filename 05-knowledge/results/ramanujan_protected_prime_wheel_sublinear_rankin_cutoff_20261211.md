# Protected prime wheels have a sublinear cutoff

**PROVED, unconditional.** Let A be any admissible set of k distinct integer offsets in [0,X], with k fixed. Here admissibility means A mod p omits at least one class for every prime p (it suffices to test p≤k). For every ε>0 and all sufficiently large X, uniformly in A, there are hit classes r_p modulo all primes up to

    B = (1+ε) X (log₂ X)² / (log X log₃ X),

which miss all of A and cover every integer offset in [0,X] outside A. The iterated logs are natural. Equivalently the limsup of the least possible B divided by X(log₂ X)²/(log X log₃ X) is at most one. In particular this applies to the full eleven-mark wheel, X=10d and 2310|d, and to locally admissible triples and quadruples, not just progressions.

CRT turns these local choices into a single chart n≡−r_p mod p. For n sufficiently large in the chart every intervening position is composite. The marks only avoid the wheel: this is not a primality claim, an Erdős #141 solution, or a matching lower bound.

## 1. The shifted origin prevents composite large-prime multiples

Write L=log X, L₂=log L, L₃=log L₂. Fix a small constant δ>0, and choose

    t=L/√L₂,      w=L L₂,
    log z=L L₃/((1+δ)L₂),      Y=B/L₂.

For large X, t<w<z<Y<B, Y²>2X, and (1+o(1))X/Y<t. First choose an integer c≥1 with c+a≠0 mod p for every a∈A and p≤t. A local choice exists by admissibility, and CRT supplies c≤∏_(p≤t)p=exp(O(t))=X^o(1). Work in the translated integer variable m=c+h. This small shift is important: a protected mark could force a default divisibility class to be unavailable at a small prime if c were fixed in advance.

Reserve all primes w<p≤z. For every prime p≤Y outside this reserve, use the default hit class h≡−c mod p if allowed; otherwise use any allowed class. Call p bad for the default if p divides M=∏_(a∈A)(c+a). There are no bad primes up to t, so a surviving m has no prime factor up to t. If it has a prime factor q>Y, its cofactor is at most (X+c)/Y<t, and must be 1. If it has a prime factor z<q≤Y, that q must be bad. Thus a surviving unmarked offset belongs to a pool consisting only of

1. m prime and >Y;
2. m z-smooth (including 1);
3. m divisible by a bad prime q>z.

The first pool has at most (1+o(1))X/L entries. For the second, the classical smooth-number upper estimate used in [Ford–Green–Konyagin–Maynard–Tao, §3](https://arxiv.org/pdf/1412.5029#page=9) is exp(−u log u+O(u log log(u+2))) times the length, with u=log(2X)/log z in our range. Here u log u=(1+δ+o(1))L₂, so this pool has o(X/L) entries. For the last, log M=O_k(L), hence there are O_k(L/log z) bad primes q>z; the count is at most O_k((X+c)L/(z log z))=o(X/L). All estimates are uniform in A. The entire pool therefore has size at most (1+o(1))X/L **before** using the reserve.

## 2. Every unmarked survivor gets the reserve saving

Independently choose a uniformly random allowed hit class at each reserve prime. For any one unmarked h, the unusable primes are exactly the prime divisors of Δ_h=∏_(a∈A)|h−a| in this range. Since 1≤Δ_h≤X^k, the sum of the reciprocals of these primes is at most kL/(w log w)=o(1), uniformly in h. At every other prime p in the reserve its survival probability is at most 1−1/p: there are at most p allowed classes and one is its own. Mertens' product theorem now gives

    Pr[h survives the reserve] ≤ (1+o(1)) log w/log z
        = (1+δ+o(1)) L₂²/(L L₃).

Here the bound applies to **all three** pools. Applying the saving to the smooth pool as well is why the smooth cutoff only needs o(X/L), not the smaller post-reserve scale. By expectation, some reserve choice leaves at most (1+δ+o(1))X L₂²/(L² L₃) actual unmarked offsets. Sequential conditional expectation also derandomizes the choice: sum the remaining survival probabilities of the offsets not yet covered and take an allowed residue that does not increase that sum.

### Pairwise control for actual reserve samples

For any distinct unmarked h,h′, let I_h be the indicator of surviving the reserve. At a given prime with u allowed classes, if either offset is forbidden the joint survival is the product of the marginals. If both are allowed and distinct modulo p, the ratio of joint to product is 1−1/(u−1)². If they occupy the same allowed class, the ratio is 1+1/(u−1); that can happen only at primes dividing h−h′. Since u≥p−k, these corrections sum in absolute value to O_k(1/w+L/(w log w)). Therefore any deterministic pool with mean μ after the reserve satisfies

    Var(∑ I_h) ≪_k μ + μ²/L₂².

In particular if μ grows, the survivor count is (1+o(1))μ with probability tending to one. This preserves the actual arithmetic overlaps; it does not assert a central limit law or a Brownian/Poisson decomposition for the wheel.

## 3. Finish below the interval width

By PNT the unused bank (Y,B] has (1+ε+o(1))X L₂²/(L² L₃) primes. For each survivor h, a prime p in this bank cannot hit h only if it divides some |h−a|. Each difference is nonzero and at most X, and is divisible by at most one bank prime since Y²>X. Thus each survivor forbids at most k bank primes. With δ<ε, greedily assign distinct bank primes to the survivors, reserving the nominated class h mod p for each. Any unused prime can take an arbitrary allowed class. This proves all assertions, with no need for any finishing prime larger than X or for a prime to hit only its nominated offset.

## What transfers from the archive

- [July S128c91](https://github.com/eliottcassidy2000/math/commit/b5d5882439a3dbae84f38c1771bf56b8edce2b53) separated the fractional coverage budget from the cost of choosing integral residue classes. The present matching keeps the marked incompatibilities explicitly; a generic fractional argument alone would not protect the marks.
- [July S173](https://github.com/eliottcassidy2000/math/commit/fc3f3ae32ab186df8e218a1b3e83f0627efd6396) uses nonnegative product tests instead of forcing cancellation through an obstructed estimate. I reread [Bedert, Lemma 4.1](https://arxiv.org/pdf/2511.16636#page=7), where dissociation also normalizes each product with one factor omitted. Here genuine independence supplies the product, and the nonzero difference product bounds how many factors may be omitted. No Lonely Runner estimate is imported.
- The Rankin reduction to a thin pool comes from [the primary prime-gap method, §3](https://arxiv.org/pdf/1412.5029#page=8). Unlike an unprotected gap, here the default class cannot simply be prescribed at every small prime. The short CRT shift makes small primes safe and leaves the large default obstructions in a quantified exceptional pool. This advances [Riemann's linear full-wheel construction](riemann_full_prime_wheel_linear_cutoff_20261211.md) and the [full-wheel Jacobsthal bracket](https://github.com/eliottcassidy2000/math/commit/83840e487d412814992e9d58fdabfb6633915d20), without changing the lower bound.
- The [finite d=9240 bracket](https://github.com/eliottcassidy2000/math/commit/1dfbf7e23c9d7b562a63a9270938d73b2e85fcf3) uses unavoidable overlaps for a lower bound, while the reserve estimate above controls overlaps for a random upper construction. The [sparse miss history](https://github.com/eliottcassidy2000/math/commit/ed4086d68e4efaea8adbb157c7a3db84023da8df) suggested keeping pairwise survival; here coincidence primes replace site independence. Neither the finite bracket nor those fluctuation laws are being transferred.
- Next test: retain the actual large-prime compatibility sets and ask whether a protected multi-hit covering cuts the remaining log₂ X cost. The independent-residue proof does not justify this.

## Finite exact replay

Seven small charts with practical parameters, not a test of the asymptotic constant. Checks all 213,607 positions in the seven intervals, including full eleven-mark cases and nonprogression triples and quadruples. The last chart contains 18 actual large-bad-prime offsets in the pre-reserve survivors. Greedy reserve choices are used for these instances; the all-X proof uses conditional expectation.

```js
const plans=[
 [23100,13,19,1800,2300,16500,Array.from({length:11},(_,j)=>j*2310)],
 [46200,13,23,3400,4200,31500,Array.from({length:11},(_,j)=>j*4620)],
 [69300,13,29,5100,5900,50000,Array.from({length:11},(_,j)=>j*6930)],
 [12000,11,17,900,1200,9500,[0,6,24]],
 [18000,11,19,1300,1700,14000,[0,6,24,60]],
 [25000,11,23,1900,2500,19500,[0,6,18,42]],
 [20000,13,17,90,1900,19000,[0,6,18,90]]
];
function run([X,t,w,z,Y,B,marks]){
 const stop=new Set(marks),ps=[],bad=new Uint8Array(B+1);
 for(let p=2;p<=B;p++)if(!bad[p]){
   ps.push(p);for(let j=2*p;j<=B;j+=p)bad[j]=1;
 }
 let c=1;for(;ps.some(p=>p<=t&&marks.some(a=>(a+c)%p===0));c++){}
 if((X+c)/Y>=t||Y*Y<=X+c)throw Error('finite guard');
 const allowed=(p,r)=>marks.every(a=>a%p!==r);
 const hits=new Map(),install=(p,r)=>{
   if(hits.has(p)||!allowed(p,r))throw Error('inadmissible');
   hits.set(p,r);
 };
 function left(){
   const hit=new Uint8Array(X+1);
   for(const [p,r] of hits)for(let h=r;h<=X;h+=p)hit[h]=1;
   return Array.from({length:X+1},(_,h)=>h).filter(h=>!stop.has(h)&&!hit[h]);
 }
 const free=p=>{let r=0;while(!allowed(p,r))r++;return r};
 const reserve=ps.filter(p=>w<p&&p<=z);
 for(const p of ps)if(p<=Y&&!(w<p&&p<=z)){
   const r=(p-c%p)%p;install(p,allowed(p,r)?r:free(p));
 }
 let counts=[0,0,0],base=left();
 for(const h of base){
   const m=h+c;
   let l=m,big=1;
   for(const p of ps){if(p*p>l)break;while(l%p===0){big=p;l/=p;}}
   big=Math.max(big,l);
   if(big<=z)counts[0]++;
   else if(big<=Y){
     if(!marks.some(a=>(c+a)%big===0))throw Error('unflagged bad factor');
     counts[1]++;
   }else {if(m!==big)throw Error('multiplier survived');counts[2]++;}
 }
 // Greedy for these finite demonstrations; proof uses conditional expectation.
 for(const p of reserve){
   const f=new Uint32Array(p);for(const h of base)f[h%p]++;
   let r=free(p);for(let j=0;j<p;j++)if(allowed(p,j)&&f[j]>f[r])r=j;
   install(p,r);base=base.filter(h=>h%p!==r);
 }
 const survivors=base.length,bank=ps.filter(p=>p>Y),used=new Set();
 for(const h of base){
   const p=bank.find(p=>!used.has(p)&&allowed(p,h%p));
   if(!p)throw Error('matching '+[X,survivors,bank.length,used.size]);used.add(p);install(p,h%p);
 }
 for(const p of bank)if(!hits.has(p))install(p,free(p));
 if(left().length||hits.size!==ps.length)throw Error('wheel check');
 return {X,k:marks.length,c,counts,survivors,bank:bank.length,checked:X+1};
}
console.log(plans.map(run));
```
