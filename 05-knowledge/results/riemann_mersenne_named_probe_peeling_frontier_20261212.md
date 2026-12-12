# A marked clock peel is cheap only if the marks are already visible

In the [Mersenne precision model](https://github.com/eliottcassidy2000/math/commit/fe422f2a802e98fe52282a24b5dd274e73117dd4), an oracle sees all active clocks and can peel the largest ones before rounding. Here we charge for discovering a mark: a probe names one fresh prime p and returns its active bit, independently 1 with probability 1/p. The reader gets at most s such probes, possibly adaptive, and may remove at most j clocks it found active. It then sees the ordinary untagged b-bit observation. Under this interface **adaptivity does not improve the leading TV retention**. The optimal threshold strategy probes the s *smallest* fresh primes above b, not the s largest.

## Exact threshold problem and asymptotic untagged read

Let B be the fresh prime list in (b,Y], Q its first s entries (or all B if there are fewer). Let N_Q be the count of active entries in Q. Let T>0 be the variation distance between the two original reciprocal-denominator laws, with finite fixed denominator bound and coprime fresh padding as before. The supremum TV for the inspection model, divided by T, is

    (1 + O(1/log b)) [ product_(p in B outside Q) (1−1/p) ] Pr(N_Q ≤ j),

uniformly in s,j,Y as b grows. The bracketed expression without the relative error is the exact optimum for the threshold event “remove every active clock in B.” Its lower bound is achieved by a fixed, named probe list. The theorem does not grant the decoder the activity transcript as part of its observation, and does not allow probes depending on the hidden original denominator.

To see the exact threshold rule, consider arbitrary independent Bernoulli rates r_i. For any fixed inspected set S, success means all unseen bits are zero and at most j inspected bits are one. Its probability is

    product_i (1−r_i) · sum_(k=0)^j e_k(r_i/(1−r_i) : i in S),

with e_k the elementary symmetric polynomial. Thus the largest s odds are optimal among fixed sets. This also proves adaptive optimality by induction: after any first probe i, the remaining problem is the same independent problem, with remaining capacity j or j−1. By induction its best continuation uses the largest s−1 remaining odds, regardless of which of those capacities was realized. So the root's entire policy can be replaced by the same fixed set consisting of i and those s−1 choices. In particular querying a smaller rate first cannot improve the maximum. Independent observations outside the threshold bank merely randomize a policy for the threshold problem. Stopping early cannot improve the optimum, since an additional queried one can be ignored except when it must be removed for threshold success.

For the TV upper bound reveal all fresh active bits as an auxiliary tag. If an active p>b survives, its factor 2^p−1 exceeds 2^b and both rounded values are zero. Otherwise the tagged contribution is at most T. This gives the exact threshold expression as the upper bound. For the lower bound use the sorted strategy above b and require threshold success, no active prime in (b/4,b], and total log₂-cost of primes at most b/4 at most b/2 minus the fixed log₂ denominator bound. The latter two events are independent of threshold success, and jointly cost O(1/log b) by the prime-count and expected log-cost bounds in the oracle proof. On the resulting event the final denominator is at most 2^(b/2), giving its own positive bin among **all** integer denominators. The denominator still splits uniquely into old and fresh parts. Signed contributions from outside this event cannot cancel these safe bins: any coincident bin comes from the very same denominator, with the same old-denominator mass difference. Coprimality and a transcript independent of the old observation are essential here. Hence the error is relative even for very rare success.

## How expensive is finding one mark?

If b=Y^(t+o(1)) and the inspected interval ends at Y^(u+o(1)), 0<t≤u≤1, the retained fraction tends to

    u · Pr(Poisson(log(u/t)) ≤ j).

This uses the same Mertens and independent-clock estimates as the [original precision curve](https://github.com/eliottcassidy2000/math/commit/9e2cf697f380cb7242445cf59c5b0dd5a6906150). With one available removal the fraction is t(1+log(u/t)). For example, at b≈Y^0.5 one oracle removal retains about 84.66% of the original TV. To reach even 75% with one removal and named status probes requires s=Y^[exp(1/2)/2+o(1)], or exponent approximately 0.82436. The obstruction is discovery, not the number of allowed deletions. This is distinct from [uniform random removal of already active clocks](https://github.com/eliottcassidy2000/math/commit/85b3b7e9ccccc413808a36311a94f16226c82c45), which has an activity list but chooses its removals differently.

Three cross-checks: [dyadic scalar decoding](https://github.com/eliottcassidy2000/math/commit/400be3522c13a21137366945354cd4c62ee47e43) is an explicit opposite case where adaptivity beats a fixed bank; [branch-specific inverse-totient retention](https://github.com/eliottcassidy2000/math/commit/4cf0999896fa8a07dd2e26bb650057a9e72cac3a) uses genuinely different donor banks after a freeze, whereas the two Bernoulli branches above keep the same ordering; [two-error sibling banks](https://github.com/eliottcassidy2000/math/commit/c37a28822cb2b005b25ee0ab9a2e6fa08801cd53) separate query count from report capacity. These are comparisons of interfaces, not implications for Carmichael's or the lonely runner conjecture.

## Integer replay

Exhaustively optimize adaptive threshold strategies on all sub-banks of seven fresh primes and compare with sorted inspection, then verify finite untagged-TV sandwich instances for the 105/5607 pair. The replay uses common-denominator integer probability weights.

```js
const P=[5n,7n,13n,17n,19n,23n,29n];
const pop=x=>x?1+pop(x&(x-1)):0;
function prod(mask){let p=1n;P.forEach((r,i)=>{if(mask>>i&1)p*=r-1n;});return p;}
const memo=new Map();
function adaptive(mask,s,j){
 if(j<0)return 0n;
 if(!s||!mask)return prod(mask);
 const key=[mask,s,j].join(",");
 if(memo.has(key))return memo.get(key);
 let t=0n;
 for(let i=0;i<P.length;i++)if(mask>>i&1){
  const left=mask^(1<<i);
  const r=(P[i]-1n)*adaptive(left,s-1,j)+adaptive(left,s-1,j-1);
  if(r>t)t=r;
 }
 memo.set(key,t);return t;
}
function sorted(mask,s,j){
 let known=0;
 for(let i=0;i<P.length&&s;i++)if(mask>>i&1){known|=1<<i;s--;}
 let z=0n;
 for(let k=known;;k=(k-1)&known){
  if(pop(k)<=j)z+=prod(mask^k);
  if(!k)break;
 }
 return z;
}
let checks=0;
for(let m=0;m<1<<P.length;m++)for(let s=0;s<=pop(m);s++)for(let j=0;j<=s;j++){
 if(adaptive(m,s,j)!==sorted(m,s,j))throw Error("inspection cap");
 checks++;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function law(M){
 const H=new Map();let x=1n,r=0n;
 do{x=2n*x%M;r++;const d=gcd(M,x-1n);H.set(d,(H.get(d)||0n)+1n);}while(x!==1n);
 return [H,r];
}
const [A,ra]=law(105n),[B,rb]=law(5607n),ALL=(1<<P.length)-1,prodP=P.reduce((a,b)=>a*b,1n);
const sample=[];
for(const b of [4,8,16,32])for(const q of [0,1,3])for(const j of [0,1,2]){
 const S=1n<<BigInt(b),big=P.reduce((m,p,i)=>m|((p>BigInt(b))<<i),0);
 let left=big,known=0;
 for(let s=0;s<q&&left;s++){known|=left&-left;left^=left&-left;}
 const H=new Map();let good=0n;
 for(let a=0;a<=ALL;a++){
  let r=a&known;
  for(let u=0;u<j&&r;u++)r^=1<<(31-Math.clz32(r)); // remove the largest queried active
  let W=1n;
  const removed=(a&known)^r;
  P.forEach((p,i)=>{if((a^removed)>>i&1)W*=(1n<<p)-1n;});
  const mass=prod(ALL^a);
  if(W*5607n<=(1n<<BigInt(b>>1)))good+=mass;
  for(const [L,co] of [[A,rb],[B,-ra]])for(const [d,k] of L){
   const bin=S/(d*W);H.set(bin,(H.get(bin)||0n)+k*co*mass);
  }
 }
 const abs=[...H.values()].reduce((s,x)=>s+(x<0n?-x:x),0n);
 const opt=sorted(big,q,j);
 let denom=1n;P.forEach((p,i)=>{if(big>>i&1)denom*=p;});
 if(66n*abs*denom>50n*opt*prodP*ra*rb||66n*abs<50n*good*ra*rb)throw Error("TV bounds");
 if(b===8&&j===1)sample.push([b,q,Number(abs)/Number(2n*ra*rb*prodP)]);
}
console.log({checks,sample});
```
