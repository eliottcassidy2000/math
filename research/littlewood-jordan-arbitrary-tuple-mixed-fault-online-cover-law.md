# Arbitrary tuple supports: exact mixed-fault cost is the ONLINE multicover number

Extends [Euler's interval mixed-fault theorem](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374bfc62/research/euler-jordan-shared-interval-mixed-fault-law.md) and Gauss's all-t interval extension. Contiguous supports are no longer required. The static worst-deletion cover number is in general strictly too small.

## Exact universal theorem

Let each physical named query report the values of a specified subset of registers, and be attempted only once. Assume there is a common admissible baseline and an admissible singleton alternative for each register. Let t be the silent whole-tuple error budget, e the announced erasure budget. Every register must occur in at least 2t+e+1 names, otherwise an indistinguishable baseline/singleton pair defeats even adaptive reading.

Define S_r(e) to be the minimax number of SUCCESSFUL attempts needed to cover every register at least r times, when an adversary may erase up to e names on the fly. This is a pure online set-multicover game; no register data are needed. Then the exact adaptive mixed-fault query complexity is
    e + S_(t+1)(e) + t.
For intervals, farthest-right greedy gives S_r(e)=max_(|D|≤e) minimum r-cover among surviving names (the preceding K_r(e)); for arbitrary sets that equality can fail.

### Upper bound

First run a pure online multicover strategy attaining S_(t+1)(e), ignoring returned values. Maintain T=t−number of identified corrupt names. After discarding each known corrupt physical tuple globally, every register still has at least T+1 retained successful reads. If all agree, each register is correct. Otherwise choose a disputed coordinate and obtain fresh reads through it until some value has T+1 occurrences among retained results. Such a value must be the true one. There are enough names even after all e erasures and identified corrupt names. Discard every name disagreeing there. If l new corrupt names are identified, the number of successful extra queries used this round is at most l: the register began with at least T+1 reports and ends at the first T+1 occurrences of true value (or already had them), so final excess reports are exactly those newly discarded. T diminishes by l, preserving the invariant on every register. Sum over rounds to get at most t more successful reads. All erasures together cost at most e.

### Lower bound

On the common baseline, follow any proposed protocol with truthful successful answers and arbitrary erasures, until every register is covered t+1 times. The protocol cannot certify earlier since any register with at most t reads has a singleton alternative compatible with at most t lies. This induces an online multicover strategy, so some erasure schedule forces at least S=S_(t+1)(e) successful reads to first cover. In that schedule stop just after S−1 successes, where a deficient register still has ≤t reports. Spend all remaining erasures immediately (no new successful data). For the next t successful attempts, answer the singleton alternative on that register whenever it is present, and the common baseline elsewhere. This is ≤t corrupt tuples relative to the baseline, and the alternative differs only on ≤t pre-threshold successful reads. Both inputs remain possible. Thus at least one more successful attempt is necessary, proving e+S+t. This argument uses the online game rather than assuming advance knowledge of deletions.

## A sharp separation: K4 plus one doubled opposite matching

Four registers 0,1,2,3; query every edge of K4 once, plus a second separately named copy of 03 and 12. Each register has four readers. For t=e=1 (r=2), the worst static deleted-name 2-cover number is K=4: after deleting any one edge there is a four-cycle avoiding it, and four edges are necessary by total incidences. The online successful number is S=5.

Proof of failure of 4 online successes: four successful pair reads must form a 2-regular multigraph. If the first successful edge is not doubled, the adversary erases its unique opposite edge; no four-edge 2-cover containing the first edge can then exist (every simple 4-cycle containing it also contains its opposite). If first edge is doubled, assume WLOG 03.

- If the next successful edge is another copy of 03, the only completion needs both copies of 12; erase one.
- If the second edge is disjoint (12), the last two successful edges must be a matching. After any third success, erase its unique still-unused opposite needed for completion.
- If the second edge is adjacent, remaining deficits require two specific edges both incident to the uncovered vertex; exactly one of those required edges is undoubled. Erase that edge as soon as attempted, or after the other is read.

Thus answering the first two edges truthfully and delaying erasure as indicated forces a fifth success, independent of policy. The upper S≤5 follows from choosing four edges of a fixed 4-cycle (if an erasure happens, the successful prefix has at most three of its edges and can be extended to a five-edge 2-cover). Alternatively the explicit finite pure multicover recurrence below certifies S=5. Hence the adaptive mixed cost is 7, rather than the static K formula's 6. Fixed 4-cover requires all eight named edges.

## Exact replay of the online cover recurrence

```js
const S=[5,6,6,9,10,12,3,9]; // bit masks for supports
const R=S.length,A=(1<<R)-1;
function pc(x){let a=0;while(x){x&=x-1;a++}return a}
function cover(q){return [0,1,2,3].every(j=>S.reduce((s,x,i)=>s+ +(!!(q>>i&1)&&!!(x>>j&1)),0)>=2)}
let K=0;
for(let d=0;d<=A;d++)if(pc(d)<=1){let q=A^d,b=99;for(let z=q;;z=(z-1)&q){if(pc(z)<b&&cover(z))b=pc(z);if(!z)break}K=Math.max(K,b)}
let memo=new Map;
function F(a,q,f){
 if(a.every(x=>!x))return 0;if(!q)return 99;
 let key=a.join("")+","+q+","+f;if(memo.has(key))return memo.get(key);
 let b=99;for(let i=0;i<R;i++)if(q>>i&1){let z=q^(1<<i),v=a.map((x,j)=>Math.max(0,x-(S[i]>>j&1)));
 if(v.join("")===a.join(""))continue;let w=1+F(v,z,f);if(f)w=Math.max(w,F(a,z,f-1));b=Math.min(b,w)}
 memo.set(key,b);return b
}
if(K!==4||F([2,2,2,2],A,1)!==5)throw Error("online gap");
```

The recurrence can omit a query which serves no deficient register: the adversary can always make that attempt successful (thereby wasting one success without decreasing erasure budget), so it cannot improve a minimax value. Successes are charged one, erasures zero. For arbitrary supports this gives a finite exact algorithm on named queries, residual demand vector, and remaining erasure count. The lower theorem does not assume the cover game can be solved efficiently.

## Three archive lenses

- [THM-3049 K4 matching-monomial tropical clutch](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/01-canon/theorems/THM-3049-k4-matching-monomial-tropical-root-extraction-clutch.md) singles out the three matching directions before contraction; the doubled opposite matching here creates an exact gap between online and offline coverage.
- [Polygon interval-parity fixed and adaptive fault budget](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/polygon-interval-parity-exact-fault-budget.md) demonstrates a different geometry where cyclic cuts rather than tuple covers are the observable. The no-reread and named faults survive the transfer, not the parity readout itself.
- [Hafner minimum positive holes](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/hafner-minimum-positive-holes.md) isolates a finite obstruction where all pair projections look feasible yet joint integral matching fails. Here every offline deletion is feasible at cost four, while the online choices cannot be made consistent.

This theorem applies to Jordan tuple readers and arbitrary support families satisfying the singleton premise. It is not a theorem about scalar aggregate sums, actual primes, or the full tournament census.
