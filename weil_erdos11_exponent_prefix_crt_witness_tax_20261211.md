# Erdős 11: the cost of a CRT certificate for a finite exponent prefix

[Conjectures.io lists Erdős 11 as open](https://conjectures.io/problems/erdos11-erdos-11). It asks about every odd n, not the finite-prefix problem below. [Granville and Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf) assign one exponent residue to a witness p²; [Hercher](https://arxiv.org/abs/2411.01964) studies actual representations. Here is a quantitative obstruction for a bounded-prefix **certificate**, not a bound on the least positive integer solving its congruences.

## Reusable witnesses and single-use witnesses

To certify that n−2^e is divisible by some prime square for every e=1,…,K, choose distinct odd primes with one residue for n at each. A prime p can mark an entire exponent residue class mod m_p=ord_(p²)(2) when its residue is a power of 2. In the model below, allow full reuse of all lifting primes (m_p=p ord_p(2)) and of the two specific unlifted primes 1093 and 3511. Any other prime may still serve as a tag that certifies **one** designated exponent. A tag can be any unused odd prime: unintended extra hits are simply not charged to its proof. This is a model of constructions without relying on unknown unlifted primes for reuse, not an assertion that there are no such primes. The CRT makes every certified pattern realizable by an odd residue class, and n can be taken above 2^K.

For a cutoff P including the two fixed exceptions, let C(P) be the maximum periodic fraction of exponents covered by one chosen class per reusable prime through P. Let C=lim C(P). If N_K is the fewest distinct prime witnesses in the model, and Q_K is the least modulus of the form 2∏p² attainable in the model (the optimizing bank can differ), then, as K→∞,
```
N_K = (1−C)K + O(K/[sqrt(log K) log log K]),
log Q_K ~ 2(1−C) K log K.
0.3048 < C < 0.3144.
```
Thus reusable witnesses can mask a little over 30% asymptotically, but roughly 69% of the exponent count is still paid for in distinct prime-square slots. The modulus cost is of order exp(c K log K), not exp(c K). A single actual target may lie far below the period of its CRT certificate; therefore this is not a lower bound on n or an exclusion of counterexamples.

## Reduction to periodic coverage

Let T(P)=Σ_(p>P, lifting) 1/m_p. The known dyadic summability argument in [the closed-core proof](https://github.com/eliottcassidy2000/math/commit/0118e8bfc1ba74845fedddc61950cb81c4d949fb) gives T(P)=O(1/(sqrt(P) log P)), so 0≤C−C(P)≤T(P). A family through P has period dividing L(P)=lcm m_p≤exp(O(P)): indeed m_p≤p(p−1), and the bound on π(P) in [Rosser–Schoenfeld](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=6) suffices. A periodic fraction differs from its count on the first K positions divided by K by at most L(P)/K.

For any certificate, the reusable witnesses through P can cover at most KC(P)+L(P) exponents. Any reusable prime above P covers at most K/m_p+1 more, and each tag only one. Therefore its distinct-prime count is at least (1−C−T(P))K−L(P). Conversely take an optimal periodic bank through P, then assign each remaining exponent its own unused tag. This uses at most (1−C+T(P))K+L(P)+π(P) witnesses. Taking P a sufficiently small constant times log K gives the displayed rate. For the modulus lower bound, any N distinct primes have product at least (N+1)!, and thus cost ≥2N log N−O(N). For the upper bound use tags among the first O(K) primes, whose sizes are O(K log K) by prime counting; the entire small bank costs O(P) in log modulus. This proves the same leading coefficient without equating the two finite optimization problems.

## Exact bounds for C

The six core periods 6,20,21,156,364,1755 have maximum C₀=13348/49140, as in [the largest-coordinate certificate](https://github.com/eliottcassidy2000/math/commit/701b619248335a5da9dd4e809278a431afde1d75). The mandatory 20–21 overlap is 1/420; phases (0,1,1,2,3,5) attain the sum of widths minus that overlap with no others.

For a lower bound keep those phases and take all noncore reusable phases through 10⁶ independently uniform. With total noncore width S, the expected extra coverage is (1−C₀)(1−∏(1−1/m_p)), at least (1−C₀)(S−S²/2) by the two-term inclusion–exclusion bound. In particular some assignment attains that lower bound.

For an upper bound, use the same earlier core-discount argument: write the actual core coverage C₀−Δ and let K_h be the sum of core widths coprime to outsider period h, subtracting 1/420 when both 20 and 21 are in that subfamily. That coprime subfamily covers at least K_h−Δ. To see the latter, add omitted core rows to that subfamily and charge their full widths minus the mandatory overlap if it has not already been counted. The outsider contributes at most (1−K_h+Δ)/h. Since the total outside raw width is <1, the upper bound is maximized at Δ=0.

Here is an explicit tail constant for the integer comparison. In [Y,2Y), primes of exact order d≤√Y divide 2^d−1 and number at most d log 2/log Y. Their total width is at most log 2/(√Y log Y). For larger order, π(2Y)≤2.51012Y/log Y gives at most 2.51012/(√Y log Y). Summing dyadically gives T(P)<11/(√P log P), hence T(10⁶)<0.0008. The integer replay computes all 78,491 outside lifting widths through 10⁶ and checks both displayed strict inequalities with directed rounding. The limited inventory check for 1093 and 3511 is not a claim about primes beyond that cutoff.

**Concrete follow-up:** determine C more sharply by a modular optimizer that keeps the correlations between reusable rows, then compare it with the same exponent-prefix cost when even one additional unlifted period is allowed full reuse.

## Three earlier repo mechanisms

* [Shared Pell periods and CRT](https://github.com/eliottcassidy2000/math/commit/fe3dfecd3f58e12cfb340e40a8786c16f7454712) separates the shared period from the product modulus. Here L(P) bounds rounding in exponent space, and 2∏p² accounts for the cost of prescribing the target.
* [Prime address volumes and repair limits](https://github.com/eliottcassidy2000/math/commit/49897fb6682e8afc30e9d36815982b65eb74afed) distinguishes a near-full main bank from a repair for the remaining holes. Here each uncovered exponent is filled by a private tag, with a quantified asymptotic cost.
* [The four-mark prime-slot packing atlas](https://github.com/eliottcassidy2000/math/commit/a7804050facbd1e7e6c3ffba47f926f93c554b1f) distinguishes reusable packings from single-slot overhead. The present slot is an exponent residue class, not a graph-face packing.

```javascript
const P=1000000, sp=new Int32Array(P+1), primes=[];
for(let i=2;i<=P;i++)if(!sp[i]){
 sp[i]=i;primes.push(i);
 if(i*i<=P)for(let j=i*i;j<=P;j+=i)if(!sp[j])sp[j]=i;
}
function pow(a,b,p){let n=1;for(;b;b=Math.floor(b/2),a=a*a%p)if(b%2)n=n*a%p;return n;}
function ord(p){
 let a=p-1,t=a;
 while(a>1){const q=sp[a];while(t%q===0&&pow(2,t/q,p)===1)t/=q;while(a%q===0)a/=q;}
 return t;
}
function pb(a,b,p){let n=1n;for(;b;b>>=1n,a=a*a%p)if(b&1n)n=n*a%p;return n;}
const gcd=(a,b)=>b?gcd(b,a%b):a, Q=1000000000000n, L=49140n, C=13348n;
const cm=[6,20,21,156,364,1755], res=[0,1,1,2,3,5];
let cover=0n;
for(let x=0;x<Number(L);x++)cover+=cm.some((m,i)=>x%m===res[i])?1n:0n;
if(cover!==C)throw Error("core cover");
const excluded=new Set([2,3,5,7,13,1093,3511]), W=[];
let Slo=0n,Shi=0n,Uhi=0n,k=0;
for(const p of primes){
 if(p===2)continue;
 const t=ord(p),q=BigInt(p),isW=pb(2n,BigInt(t),q*q)===1n;
 if(isW)W.push(p);
 if(excluded.has(p)||isW)continue;
 const m=p*t,M=BigInt(m),cop=cm.filter(x=>gcd(x,m)===1);
 let K=cop.reduce((a,b)=>a+L/BigInt(b),0n);
 if(cop.includes(20)&&cop.includes(21))K-=L/420n;
 Slo+=Q/M;Shi+=(Q+M-1n)/M;Uhi+=((L-K)*Q+L*M-1n)/(L*M);
 k++;
}
if(String(W)!=="1093,3511")throw Error("Wieferich inventory");
if(Shi+800000000n>=Q)throw Error("needed for discounted bound");
const lower=Number(C)/Number(L)+(1-Number(C)/Number(L))*(Number(Slo)/Number(Q)-(Number(Slo)/Number(Q))**2/2);
const upper=Number(C)/Number(L)+Number(Uhi+800000000n)/Number(Q);
const D=2n*L*Q*Q, N=2n*C*Q*Q+(L-C)*(2n*Slo*Q-Slo*Slo);
if(!(N*10000n>3048n*D))throw Error("lower report");
if(!((C*Q+L*(Uhi+800000000n))*10000n < 3144n*L*Q))throw Error("upper report");
console.log({k,W,Slo:String(Slo),Shi:String(Shi),Uhi:String(Uhi),lower,upper});
```
