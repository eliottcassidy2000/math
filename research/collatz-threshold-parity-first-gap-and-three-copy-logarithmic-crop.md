# The first parity-vs-location gap and a three-copy logarithmic Collatz crop

In the [consecutive-rail threshold model](https://github.com/eliottcassidy2000/abstract-structures/blob/c31bc8eef4fe804414de87fed9c5663a17f4f95d/concepts/cut-codes/collatz-consecutive-rails-logarithmic-once-only-location.md), the two tasks agree on small banks, as in the [census through 16 scales](https://github.com/eliottcassidy2000/math/blob/2d00fcdc3df75e739b5fd06497d2bbf1b84a5c76/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md). They do **not** agree at every size. At **21 scales (42 boards)** the exact class decision is **9 adaptive reads**, versus **10** to locate the board. The fixed class budget is 123. This is the first separation at an even board count. In addition, *three physical copies per cut suffice for the full logarithmic one-lie comparison bound*, without an aperture factor growing like $\log G$.

## A three-length exact state

The honest candidates are an interval, because every comparison is a cut of the line. When that interval is nonempty, the one-lie-only candidates are immediate left and right extensions: only removing the strongest lower bound or strongest upper bound can enlarge it. Use lengths $(l,a,r)$ for left extension, honest interval, right extension. Reflection exchanges $l,r$ and an overall parity flip does not affect difficulty. The exact recurrence is as follows.

- A cut strictly inside the honest interval at offset $x\in(0,a)$ leaves either $(l,x,a-x)$ or $(x,a-x,r)$.
- A cut after $t\le l$ candidates leaves one live-honest branch $(l-t,a,r)$. On the other branch the lie is spent and the remaining candidates are two blocks of lengths $t,a$, with a gap of length $l-t$. Starting from the original alternating labels, the last label of the first block equals the first label of the second block iff that gap is odd. Consequently that branch needs to distinguish $t+a-[l-t\ {\rm odd}]$ *runs* for class decision, versus $t+a$ individual candidates for location. Once the lie is spent, a balanced threshold search on runs attains the binary-leaf bound, and any terminal leaf is contiguous among the possible candidates so it cannot cover two separated runs.
- A cut at or right of the other end is the reflected rule.

This is an exact recursion, with no candidate mask or query-history table. Each state requires at most a linear number of cut trials. The replay uses the usual weight bound only as a safe pruning test: $a$ honest candidates contribute $a(d+1)$ suffix transcripts at depth $d$, the spent candidates contribute $l+r$, and each leaf accepts at most two candidates for class or one for location. The two-interval property on the spent branch gives the two-candidate class bound. A constant query may be skipped: its true answer is already known, and feeding that answer to the original policy preserves correctness on all feasible boards.

| Maximum depth | Class capacity (boards) | Location capacity (boards) |
|---:|---:|---:|
| 5 | 4 | 4 |
| 6 | 7 | 7 |
| 7 | 12 | 12 |
| 8 | 22 | 22 |
| 9 | 42 | 40 |
| 10 | 78 | 76 |
| 11 | 146 | 142 |

The capacities include odd board counts as abstract ordered libraries; an even board count is the literal paired case. Removing an end board preserves alternating order and cannot increase the cost, and the cap test therefore uses binary search. An independent direct set-of-candidates replay checks the key 40/41 location and 42/43 class boundaries.

## Exactly three physical copies and the smaller aperture

Simulate any unlimited-copy comparison strategy. Once a threshold has actually been read three times, its majority is its true bit under one lie. For **all later requests at that same threshold**, feed the certified true bit to the simulated strategy, without physically querying. The simulated transcript has at most the one original wrong bit, so the original correctness and worst-case depth bounds still apply. Thus every strategy in the full threshold library has a no-longer simulation using at most three physical cells per cut. Three are also necessary at each adjacent cut if the full classifier is to exist: the two adjacent boards have opposite labels and differ only at that cut, so with at most two copies an adversary can keep them ambiguous. This is stronger than protecting each individual search comparison separately.

In the [factored threshold construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c31bc8eef4fe804414de87fed9c5663a17f4f95d/concepts/cut-codes/collatz-consecutive-rails-logarithmic-once-only-location.md) choose $q$ a positive multiple of 1536 with $q\ge(-\ell)/4$. The difference-of-squares root window for each cut has width at least $6\sqrt{q/(-\ell)}\ge3$. Since its left endpoint is strict and its right endpoint is allowed, it contains at least three integers. Each gives a distinct cell. This works for either rail, and $q=O(G)$; the square side is $\sqrt{qm}+O_G(1)$ on the constructed unbounded subsequence of starts. With the [one-error comparison search of Rivest, Meyer, Kleitman, Winklmann and Spencer](https://people.csail.mit.edu/rivest/pubs/RMSKW80.pdf), this yields $\log_2 G+\log_2\log_2G+O(1)$ adaptive reads in a square of side $O(\sqrt{Gm})$, using three cells per cut. The claim is on the exceptional constructed rail banks, not on arbitrary starts, and does not prove Collatz.

```js
function solver(parity){
 const memo=new Map;
 function can(l,a,r,d){
  if(l>r)[l,r]=[r,l];
  const n=l+a+r;if(n<=1)return true;if(d<=0)return false;
  if((d+1)*a+l+r>(parity?2:1)*2**d)return false;
  const key=((l*2048+a)*2048+r)*32+d;if(memo.has(key))return memo.get(key);
  const lim=2**(d-1);
  for(let j=0;j<=n;j++){
   const t=(n>>1)+(j%2?-((j+1)>>1):j>>1);if(t<1||t>=n)continue;
   let y;
   if(t<=l)y=t+a-(parity&&((l-t)&1)?1:0)<=lim&&can(l-t,a,r,d-1);
   else if(t>=l+a)y=n-t+a-(parity&&((t-l-a)&1)?1:0)<=lim&&can(l,a,t-l-a,d-1);
   else{const x=t-l;y=can(l,x,a-x,d-1)&&can(x,a-x,r,d-1);}
   if(y){memo.set(key,true);return true;}
  }memo.set(key,false);return false;
 }return {can,memo};
}
function cap(s,d){let l=0,r=1;while(s.can(0,r,0,d))r*=2;while(r-l>1){let m=(l+r)>>1;if(s.can(0,m,0,d))l=m;else r=m;}return l;}
const S=solver(true),T=solver(false);
const H=Array.from({length:12},(_,d)=>[cap(S,d),cap(T,d)]);
if(JSON.stringify(H)!=='[[1,1],[1,1],[1,1],[2,2],[2,2],[4,4],[7,7],[12,12],[22,22],[42,40],[78,76],[146,142]]')throw Error('capacity');```
