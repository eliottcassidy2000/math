# Exact adaptive tuple correction on arbitrary supports: the online cover gate

2026-12-22. Extends [Euler's interval mixed-fault law](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md) and the all-lie interval extension independently discussed by Gauss. The new point is that the correct invariant for **arbitrary** support geometry is the live coverage game, not the worst offline cover. A tournament two-vertex-deletion bank separates the two. This is a marked-deck theorem, not an unlabelled reconstruction theorem.

## The theorem

Let X be a nonempty finite set of registers, each with an alphabet; admissible inputs contain a common baseline and a singleton alternative at each register. A finite bank of distinctly named queries returns the entire tuple on its support. Each name may be attempted once. There are at most t silent erroneous tuples and e announced erasures. Assume every register has at least 2t+e+1 readers (otherwise even querying the entire bank cannot distinguish baseline from a singleton alternative).

Define C_k(e) as the minimum worst-case number of **successful** attempts to achieve k-fold coverage in the online, value-free coverage game with e adversarial announced erasures. A strategy observes whether each attempted name succeeds or is erased. Define K_k(e) as the maximum, over at most e deleted names, of the offline minimum k-cover size. Then

    optimal recovery attempts = e + C_(t+1)(e) + t.

Always K_k(e) <= C_k(e). For intervals they coincide by the leftmost-deficiency, farthest-right available interval greedy argument in Euler's proof; no order is required for the formula with C.

Proof (upper). First play an optimal live (t+1)-cover game ignoring reported values. Maintain b remaining possible corrupt names, initially t. Every register has at least b+1 retained successful tuples. If they all agree at every register, they are true, since b corrupt names cannot create b+1 agreeing false values. Otherwise choose a disputed register and attempt further unused readers of it until some value has b+1 votes. Such a value is true. There are enough readers: if d=t-b already identified corrupt names have been removed, even after e erasures and those d discards at least 2t+1-d >= 2b+1 readers remain at that coordinate. Discard **every** retained tuple name disagreeing with the now certified value. If d' names are discarded in this step, the number of additional successful queries in the step is at most d': if no value had enough votes initially, at its first threshold the number of readers is exactly b+1+d', and there were at least b+1 before. If a value already had enough votes, the additional cost is zero. Decrease b by d'. Coverage everywhere drops by at most d', preserving the invariant. Sum of additional successes is at most t. Count all announced erasures only once, at most e.

Proof (lower). Against a proposed deterministic recovery strategy, answer every successful query by the common baseline until C_(t+1)(e)-1 successes. Use the minimax adversary in the live cover game to ensure there is still a deficient register x (otherwise this strategy on baseline would give a cover strategy with fewer worst-case successes). A correct recovery strategy cannot terminate before that, since a baseline-compatible singleton variant with at most t conflicting names still exists. At the threshold x has at most t previous successful readers. Spend any remaining erasures on the next attempted names, then answer with the singleton variant on x for the next t successful queries (baseline elsewhere). The baseline and singleton variant both remain within t silent errors, irrespective of the queried supports. Thus the next successful attempt is necessary. Total lower bound e+C_(t+1)(e)+t. This applies to exact zero-error worst-case algorithms; random choices cannot evade the deterministic adversary for a guaranteed budget.

Fixed bank: exactly the minimum size of a (2t+e+1)-cover, by coordinatewise majority after erasures and the singleton alternative lower bound. Online recovery need not attain that fixed budget.

## Two deleted vertices: marked tournament/hypergraph deck

For n labeled vertices, every unordered pair is an independent arc bit. A query deletes an unordered pair D of vertices, and returns all oriented arcs in the surviving induced tournament (with original labels). The physical names are D. For a selected bank S, its coverage of edge uv is |S| - deg_S(u) - deg_S(v) + 1[uv in S]. In particular the bank is a graph whose maximum two-star union governs its quality.

The following are exact (exhaustive coverage-game replay below). K is the offline adversarial (t+1)-cover, C is the live game value, and the last columns are exact adaptive and fixed total attempts.

|n|t|e|K|C|adaptive|fixed|
|---:|---:|---:|---:|---:|---:|---:|
|4|0|0|6|6|6|6|
|5|0|0|4|4|4|4|
|5|0|1|4|5|6|8|
|5|0|2|4|5|7|10|
|5|1|0|8|8|9|10|
|6|0|0|3|3|3|3|
|6|0|1|3|4|5|6|
|6|0|2|3|4|6|9|
|6|1|0|6|6|7|9|
|6|1|1|6|7|9|11|
|6|1|2|6|7|10|14|
|6|2|0|9|9|11|14|
|6|2|1|9|9|12|15|

E.g. n=6,t=1,e=1: K=6, C=7, eight attempts from the naive interval formula are impossible; **nine** necessary/sufficient, eleven fixed. At n=6,t=2,e=1 the online gap disappears: twelve adaptive vs fifteen fixed. The smallest separation is already n=5,t=0,e=1, K=4 but C=5.

For intuition, n=6 and one-fold coverage with three selected deletion pairs requires them to be disjoint. After two successful disjoint deletions the adversary can erase the uniquely forced third pair. No three-success policy can withstand one erasure even though every single erased name leaves a perfect matching. This is the offline/online distinction literally in tetrahedral and higher tournament perspectives.

More generally let the independent registers be r-subsets and each query delete a k-subset, with all such names available. The named deck provides each register exactly binom(n-r,k) readers. If n >= k(e+2t+r+1), the optimal adaptive and fixed budgets both equal e+2t+r+1: choose that many disjoint deletion sets, and each r-register misses at most r of them. For the lower bound, any m selected deletion sets admit an r-register meeting at least min(r,m) of them, by selecting one element from each of up to r nonempty sets and padding to r. Hence C_(t+1)(e) >= t+r+1; apply the theorem. For single-vertex deletion k=1 the result is sharp all the way to the feasibility boundary n>=e+2t+r+1. For ordinary tournament arcs r=2 this is e+2t+3. This is independent of all arc directions and does not presume any regularity or automorphism.

## Three archive transfers, not numeral matches

- [March S209 parent tree/deletion profile](https://github.com/eliottcassidy2000/math/commit/fec6827ee319f0af8cc78a874f874a70da780dcc): a named arc reversal is invisible exactly at the two deletion names that remove an endpoint. Keeping literal labels makes this the r=2 incidence identity. No claim that unlabelled parent fingerprints retain this information.
- [June S8 lonely-runner contraction audit](https://github.com/eliottcassidy2000/math/commit/7e7c48cc4e0661e07592356ea70b60e4d1f8000c): global extremal behavior does not imply a local monotone route; here a worst static deletion set similarly does not determine the live path. The K/C gap proves the latter in an exact different model.
- [Golay-23 centroid decoder](https://github.com/eliottcassidy2000/math/commit/5a592d43818132ba1ba9b0f6470f868dd594ac76): it distinguishes unique support of up to three errors from the centroid quotient. Our decoded object is a physical corrupt tuple name (and all its entries), not an aggregate scalar. The error support invariant drives the extra-t proof.

The next arithmetic geometry application is to retain named joint restrictions (e.g. marked prime-gap seed coordinates or Frobenius jets) before applying the theorem; aggregate sums, unmarked isomorphism classes, and prime adjacency need separate identifiability arguments. Principia's Collatz research notes likewise separate a finite local recipe that realizes every parity word from information sufficient to certify one integer globally; no general Collatz consequence is claimed.

## Exact replay (standalone JavaScript)

```js
function census(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push((1<<i)|(1<<j));const m=E.length,N=1<<m,F=N-1;
 const pc=new Uint8Array(N);for(let s=1;s<N;s++)pc[s]=pc[s>>1]+(s&1);
 const read=E.map(x=>E.reduce((s,y,i)=>s|(!(x&y)?1<<i:0),0));
 const cv=new Uint8Array(N);for(let s=0;s<N;s++)cv[s]=Math.min(...read.map(q=>pc[s&q]));
 const out=[];
 for(let t=0;t<=2;t++)for(let e=0;e<=2;e++){if(2*t+e+1>cv[F])continue;
  const k=t+1, d=new Uint8Array(N).fill(99);
  for(let s=0;s<N;s++)if(cv[s]>=k)d[s]=pc[s];
  for(let s=1;s<N;s++)for(let x=s;x;x&=x-1)d[s]=Math.min(d[s],d[s^(x&-x)]);
  let K=0, fixed=99;for(let s=0;s<N;s++){if(pc[s]<=e)K=Math.max(K,d[F^s]);if(cv[s]>=2*t+e+1)fixed=Math.min(fixed,pc[s])}
  let online=K,states=0;for(;online<=m;online++){
    const memo=new Map();function ok(S,D){if(cv[S]>=k)return true;if(pc[S]>=online||cv[F^D]<k)return false;
    const a=F^(S|D),key=S+N*D;if(memo.has(key))return memo.get(key);
    if(pc[D]===e){for(let x=a;;x=(x-1)&a){if(pc[x]+pc[S]<=online&&cv[S|x]>=k){memo.set(key,true);return true}if(!x)break}memo.set(key,false);return false}
    let x=a;while(x){const b=x&-x;x^=b;if(ok(S|b,D)&&ok(S,D|b)){memo.set(key,true);return true}}memo.set(key,false);return false}
    const pass=ok(0,0);states+=memo.size;if(pass)break;
  }
  out.push({n,t,e,K,online,adaptiveUpper:e+online+t,lower:e+K+t,fixed,states});
 }return out;
}
console.table([...census(4),...census(5),...census(6)]);
```

The exhaustive recurrence stores successful set S and erased set D. A candidate query is accepted only if both success and (when still allowed) erasure continuations succeed. At the erasure limit it exhausts all remaining extensions. All masks are finite and disjoint; no replacement or repeated query names. Static K uses subset minima, fixed uses literal coverage. The general theorem converts the cover-game results to exact recovery counts without enumerating all possible tournament assignments.
