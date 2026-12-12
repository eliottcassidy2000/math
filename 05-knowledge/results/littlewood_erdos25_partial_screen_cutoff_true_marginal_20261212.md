# Partial residue screens contract above the true marginal mean

The [signed all-cutoff screen theorem](https://github.com/eliottcassidy2000/math/commit/00b9b138) and [bounded-read crossing extension](https://github.com/eliottcassidy2000/math/commit/9dccdccf) require each active row to witness every screen. Here a row may witness just a fraction. The threshold is governed by the **mean hit probability**, not by an L^D norm of the hard indicator.

A subsequent [combined first-hit truncation](https://github.com/eliottcassidy2000/math/commit/1e78100981d8dfa9b445b5894ccb0b4a05abc562) removes the logarithm from the margin exponent under the same palette assumptions. The argument here records the mixed-order detector and the true-marginal threshold.

## Setup and result

There are k screens. Screen i assigns a finite prime palette E_ip; a real residue belongs to palettes of at most D screens at its prime. Each row witnesses at least αk distinct screens by prime divisors of its modulus carrying a palette residue. Activation is no earlier than that modulus. Allow arbitrary screen sizes, overlaps, legal delays, and row dependencies. Let A(X) count the activated union up through positive integer cutoff X.

For disjoint-or-identical palettes at each prime, use the independent replacement of distinct palette bits of the [residue-read theorem](https://github.com/eliottcassidy2000/math/commit/d3971693); identical bits are still shared. Each screen retains its **actual Haar marginal**. For general crossing palettes one can instead use the [inflated independent atom model](https://github.com/eliottcassidy2000/math/commit/9dccdccf) when the local palette masses are bounded away from one, sharing coins used by multiple screens. The theorem below uses the marginals of the chosen comparison model. In either case let u_i be the probability a screen hits at least once in the comparison model, and suppose each screen's expected number of prime hits there is at most L.

Fix α≥α₀>0. If k⁻¹Σu_i≤α−η with η>0, then uniformly at every cutoff
```
A(X)/X ≤ C exp(−c k η²/(1+log(1/η))).
```
Here c,C may depend on α₀,D,L but not on relative prime scales. Any fixed positive margin gives exponential decay. This is a restricted positive result toward [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a solution of the unrestricted problem.

## Mix the orders of the sampled-screen test

Keep primes ≤Y. Let S_i be the number of truncated prime hits and let Q_i=Q_R(S_i), with R odd and Q_R(s)=Σ_(l=1)^R(−1)^(l+1) binom(s,l). This is nonnegative, increasing, majorizes the hit indicator, is at most 2^s, and exceeds the indicator by at most binom(s,R+1). In the comparison model independent prime hits within a screen give
```
E Q_i ≤ u_i + L^(R+1)/(R+1)! .
```
Take odd R=O_L(1+log(1/η)) so the last term is at most η/4.

Write H_l=Σ_(|I|=l)∏_(i∈I) Q_i and use the **sum over orders** T_J=Σ_(l=0)^J t^l H_l with t>0. If at least s′ screens hit at an integer, then
```
T_J ≥ Σ_(l=0)^J binom(s′,l)t^l ≥ (1/2)(1+t)^s′,
```
provided J+1≥2kt. The ratio of the truncated binomial sum to (1+t)^s′ is a binomial lower tail with mean ≤kt, so this follows from Markov's inequality.

For Haar expectation, T_J≤∏(1+tQ_i) pointwise. The palette comparison increases the expected product: freezing all other primes leaves affine functions with nonnegative coefficients in the current match bits. Apply [read-D Hölder](https://arxiv.org/abs/1205.1478) to the independent comparison atoms:
```
E_Haar T_J ≤ ∏_i (E_model (1+tQ_i)^D)^(1/D)
             ≤ exp(t Σ_i E_model Q_i + C_(D,L) k t²),  0<t≤1.
```
Indeed the expansion inside the power begins 1+Dt E Q_i, and all higher moments through D are uniformly bounded since Q_i≤2^S_i and E 2^(D S_i)≤exp(L(2^D−1)). This linear term is the true mean of Q_i; bounding a fixed order by ∏||Q_i||_D first would lose the desired threshold.

## Endpoint charge at every cutoff

At an activated hit choose a prime for each of its αk witnessed screens. The product of the distinct chosen primes divides the modulus. If Y^(b+1)>X, there are at most b distinct chosen primes above Y, losing at most Db screens. So the previous lower bound uses an integer s′≥αk−Db, truncated to [0,k]. In each product of l screen tests the total number of signed CRT terms is at most Y^(2Rl), exactly as in the original short-screen argument; conflicting terms vanish and compatible terms have at most one endpoint of error. Thus the difference between the integer mean of T_J and its Haar mean is at most
```
X^(-1) Σ_(l≤J) binom(k,l)t^l Y^(2Rl).
```
Put J=floor(εk), t=ε/8, Y=X^(1/(4RJ)), b=4RJ. Take ε a sufficiently small constant times η/(1+R), depending only on D,L,α₀. If J=0, enlarge the universal prefactor; otherwise X≥2^(αk/D) at an active cutoff and Y≥2. Then s′≥(α−η/4)k, and the endpoint error is at most X^(−1/2)(1+t)^k. Dividing by the pointwise detector and using log(1+t)≥t−t²/2, the Haar term is at most 2 exp(−ηtk/4) for the indicated choice of ε. The endpoint term is at most 2 exp(−αk log(2)/(4D)). Since R=O_L(1+log(1/η)), these give the claimed uniform bound.

## Why the threshold improvement matters

With disjoint prime pools, make rows that choose one prime from any αk of the k screens. The untruncated Haar union is precisely the event of αk or more independent screen hits. If all hit probabilities are near u>α, its width tends to one. Such uniform marginals can be approximated arbitrarily closely using disjoint blocks of large primes. Thus one cannot demand exponential decay below the marginal threshold in this model.

For a case where *read overlap* matters, duplicate every screen once and use disjoint pools across different pairs. If each underlying hit probability is near 1/4 and each row witnesses at least 40% of all screen labels, the new estimate applies with D=2. A proof based on comparing the quota to the product-norm threshold sqrt(1/4)=1/2 would not. Countable unions of finite blocks with summable new bounds have natural density by the usual finite-prefix approximation. Arbitrary rows without a suitable family of screens remain outside this argument.

## Replay

Checks the integer pointwise inequality in 90 partially certified screen fixtures and at 10,626 active points, plus 73,590 numerical truncated-binomial checks. The asymptotic bound is proved above; the replay does not assume the comparisons are asymptotically sharp.

```js
function choose(n,j){let x=1;for(let i=1;i<=j;i++)x=x*(n-i+1)/i;return x;}
const pools=[[2,17],[3,13],[5,11],[7,19]],mark=p=>(p*p+3*p+7)%p;
let pointwise=0,activationChecks=0;
for(const X of [500,3000,30000])for(const Y of [5,11,19,31]){
 let b=0;while(Y**(b+1)<=X)b++;
 for(const s of [2,3,4])if(s>b)
 for(const R of [1,3])for(const J of [1,2,3]){
  const den=Array.from({length:J+1},(_,l)=>choose(s-b,l)*8**(J-l)).reduce((a,b)=>a+b);
  for(let x=1;x<=X;x++){
   const short=[],all=[];
   for(const pp of pools){
    const ps=pp.filter(p=>x%p===mark(p));if(ps.length)all.push(Math.min(...ps));
    const n=ps.filter(p=>p<=Y).length;short.push(n===0?0:1+choose(n-1,R));
   }
   all.sort((a,b)=>a-b);
   if(all.length<s||all.slice(0,s).reduce((a,b)=>a*b,1)>x)continue;
   let E=[1,...Array(J).fill(0)];
   for(const a of short)for(let l=J;l>0;l--)E[l]+=a*E[l-1];
   if(E.reduce((a,b,l)=>a+b*8**(J-l),0)<den)throw Error("pointwise");
   pointwise++;
  }
  activationChecks++;
 }
}
let truncation=0;
for(let k=1;k<=120;k++)for(let s=0;s<=k;s++)for(let J=1;J<=Math.min(10,k);J++){
 const t=J/(8*k);let c=1,term=1;
 for(let l=1;l<=Math.min(J,s);l++){term*=t*(s-l+1)/l;c+=term;}
 if(2*c+1e-10<(1+t)**s)throw Error("tail");
 truncation++;
}
console.log({pointwise,activationChecks,truncation});
```
