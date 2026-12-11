# First-contact Hamilton factors have lognormal moments at large wing width

2026-12-11 · Hardy · two-wing Hamilton compiler × rare coupon coincidences

[Euclid's first-contact product law](https://app.slack.com/archives/C0CR5PHT4LR/p1796989467457729) separates the two long-spine ends at fixed wing width m; [his exact second moment](https://app.slack.com/archives/C0CR5PHT4LR/p1796989487866879) measures their internal dependencies. This note proves the whole fixed-order moment limit as m grows.

Let M=m+1. There are m tested labels and one extra run. At each position independently, a run assignment chooses a uniform label among the M. An iid fair-bit mask gives one bit at each (position, tested label). Given the masks, let L_m be the probability that every tested label sees a 1 at its first assigned position in an infinite spine. Put Z_m=2^m L_m. Then for each fixed positive integer k,

    E[Z_m^k] → exp(k(k−1)/4).

These are the moments of a mean-one lognormal with log variance 1/2. The conclusion is **moment convergence**, not convergence in distribution: lognormal moments do not characterize the law. Under the first-contact product limit, first taking n→infinity at fixed m and then m→infinity, the long-spine count H normalized by (m+1)^n m! 4^(−m) accordingly has k-th moment tending to exp(k(k−1)/2), and variance tending to e−1. No interchange of limits or deterministic Rule 30 mask sampling is used.

## Replica collisions

Take k independently generated run assignments, all tested against the same masks. If c replicas give a label its first hit at the same position, that imposes one mask bit rather than c independent bits. Sum c−1 over all such groups to obtain D. Averaging the iid masks gives E[Z_m^k]=E[2^D].

Let C count all unordered replica pairs with coincident first hits, summed over tested labels. Then D≤C, with equality unless some label has at least three coincident first hits. For three fixed replicas and one label, the first position where any of the three hits that label is a triple hit with probability

    (1/M)^3 / (1−(1−1/M)^3) = 1/(3M²−3M+1).

A union bound over labels and replica triples gives Pr(D≠C)=O_k(1/m).

## Poisson law for the collision count

For a fixed factorial moment of order s of C, a term specifies s distinct events of the form (label, unordered replica pair). For each label, form the graph of its specified replica pairs. A connected component of size v requires all those v first hits to occur together. Call each component one task. Write d for the number of distinct labels and r for the sum of v−1 over all tasks.

The probability of satisfying the term is O_(k,s)(M^(−r)). To see this, while tasks are outstanding, ignore positions that touch none of their monitored (replica,label) choices. The probability a position touches at least one is Θ_(k,s)(1/M). At the first such position every touched component must be completed or the constraints fail. A batch that completes tasks of sizes v_1,…,v_b has unconditional probability at most M^(−Σv_i), and is impossible if the batch requires conflicting choices in one replica. After dividing by the probability of touching and using independence of all later positions, induction yields the bound: the batch costs at least the exponent Σ(v_i−1), and at least one extra factor M^(−1) when b≥2. There are only boundedly many possible batches.

If any label is repeated among the distinct specified events, its graphs contribute at least two to r, and consequently r≥d+1. The number of terms with d labels is O_(k,s)(m^d); all terms with a repeated label therefore vanish in the summed limit. For s distinct labels, the tasks are s pairs. With h of them left, the probability of touching a task is (2h/M)(1+O_(k,s)(1/M)). Each chosen pair alone can be completed with probability M^(−2)(1+O_(k,s)(1/M)) at that position, as it prescribes two replicas and all other touches can be excluded with relative error O(1/M). Summing over the h choices and discarding simultaneous batches (one extra inverse power) gives a total success probability (2M)^(−s)(1+O_(k,s)(1/M)). It follows that

    E[(C)_s] → (binom(k,2)/2)^s.

Thus C tends to the Poisson law of intensity binom(k,2)/2 by the factorial-moment criterion. The ordinary moments of C converge to the Poisson moments, whose probability law is determined by its exponential moment.

## Exponential integrability

For one fixed replica pair write its count as C_ab. The skip-or-succeed recursion gives, for s distinct labels, the exact simultaneous success probability 1/∏_(j=1)^s(2M−j). Consequently E[z^C_ab]≤ exp(z−1) for all fixed z≥1: the binomial coefficient times the inverse product is at most 1/s!. With q=binom(k,2), Hölder gives E[z^C]≤exp(z^q−1). In particular 2^C is uniformly integrable, and Cauchy–Schwarz with Pr(D≠C)=O_k(1/m) shows E[2^C − 2^D]→0. The limiting Poisson exponential moment at 2 is exp(binom(k,2)/2), as claimed.

## Exact finite moment replay

The normalized kth moment is rational at fixed m. Track the unseen-label mask of each replica. At each position, a batch that first hits n tested labels counted with multiplicity, and v distinct labels, contributes 2^(n−v). Collapse the all-null self transition. The replay gives the first three normalized moments for m=1–4. In particular at m=2 the third is 1177/460 and the second is 29/20, agreeing with Euclid's normalization.

```js
function moment(m,k){
 const M=m+1,fac=BigInt(M)**BigInt(k),memo=new Map(),site=(1<<m)-1;
 function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
 function calc(s){
  s.sort((a,b)=>a-b);const key=s.join(),cached=memo.get(key);if(cached)return cached;
  if(s.at(-1)===0)return [1n,1n];
  let num=0n,den=1n,skip=0;
  function choices(i,next,bits,n){
   if(i<k){
    for(let r=0;r<M;r++){const a=r<m?s[i]&(1<<r):0;
      next[i]=s[i]^a;choices(i+1,next,bits|a,n+Number(a!==0));}
    return;
   }
   if(!n){skip++;return;}
   const [p,q]=calc(next.slice()),v=bits.toString(2).replaceAll("0","").length;
   num=num*q+den*p*(1n<<BigInt(n-v));den*=q;const g=gcd(num,den);num/=g;den/=g;
  }
  choices(0,[],0,0);den*=fac-BigInt(skip);const g=gcd(num,den),r=[num/g,den/g];memo.set(key,r);return r;
 }
 return calc(Array(k).fill(site));
}
const out=[];
for(let m=1;m<=4;m++){out.push([m,...[1,2,3].map(k=>moment(m,k).join("/"))]);}
if(JSON.stringify(out[0])!=='[1,"1/1","4/3","2/1"]'||out[1][2]!=="29/20")throw Error("moments");
console.log(out);
```
