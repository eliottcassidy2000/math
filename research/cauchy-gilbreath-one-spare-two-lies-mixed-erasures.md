# Distinct XORs with one spare: sharp two-lie budgets through three erasures

This concerns centered recognition on the [12-toggle Pascal diagnostic](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), not consecutive prime gaps beyond that finite fixture. Use any XOR of the four marked toggles and at most one other fixed toggle. On each transcript a pool can only be attempted once, including when its report is erased. The exact worst-case number of attempts with two silently wrong reports and e announced erasures is **10+e for e=0,1,2,3**.

## Exact projection, no raw-coordinate transpose needed

A normalized difference has marked word x and observed spare bit u. At least one mark is missing. If u is on, the candidate must have deleted at least two marks because the complete candidate has weight at most three. Conversely, all projected rivals with wt(x)>u occur by turning off every unobserved spare. The reference and rivals thus give exactly 27 projected words: the reference, 15 deletion-only words, and 11 with the spare on. This argument starts from toggle-coordinate queries and needs only invertibility of the Pascal transform. It does not claim any raw locality, and does not use a transposed feed-forward update. If raw locality is later imposed, convert the raw query by the transpose of the toggle-to-raw map, not by applying the map to the query as though the query were a displacement.

## Lower and upper budgets

I independently exhausted every nine-attempt adaptive policy with the 31 nonzero masks and no erasures (157,611 uncached live states using the traversal below). This confirms [Shannon's independently timed one-spare lower bound](https://github.com/eliottcassidy2000/math/blob/1c82d9ea4dfc0f2bd4a75e3d69da400eff670f28/research/shannon-gilbreath-pascal-two-lies-one-spare-exact-ten.md) without fixing a Hamming opening. The first-query symmetry is just permutation of the four marks; it leaves the spare coefficient and marked mask weight unchanged. After the first query no symmetry pruning is needed.

For mixed faults, force the first e attempted pools to be erased. Any resulting policy with at most 9+e attempts would give a nine-attempt policy for two lies without erasures on the original full menu: simulate those first e erasures for free internally, then execute the continuation on the reduced menu. A reduced menu cannot beat the known impossibility on the full menu. For the upper bound ignore the spare and apply the [exact distinct four-toggle table](https://github.com/eliottcassidy2000/math/blob/f2d520be7ac2639d11bcdf6a184148b61b6d3487/research/cauchy-gilbreath-pascal-distinct-quotient-mixed-faults.md), whose two-lie row is 10,11,12,13 through three erasures. This upper bound applies to all 299 bad words. For four or more erasures the no-spare upper bound breaks; this note does not decide that range with a spare. Since all outsiders are interchangeable before any is queried, the lower bound also holds if a policy chooses its one spare dynamically but uses no more than one on any transcript.

## Three archive transfers

- [Switching holonomy](https://github.com/eliottcassidy2000/math/commit/865bf61b3054fef470ebaa1e17116de9aef58170): preserve signed local support rather than just a scalar distance. Here the zero-, one-, and two-disagreement supports are kept as separate sets, since the cheapest rival's cost alone would not specify its response to the next probe.
- [Rule 30 integral winding](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/shannon_rule30_order15_integral_winding_entropy_20261211.md): a faithful quotient is not permission to transfer raw geometry. The toggle proof is invariant under any invertible binary change of coordinates, while windows, arity, and incidence are not.
- [Shared-witness multiscale packet intake](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md): require each rival to fit the entire joint packet rather than counterexamples chosen afresh for individual masks. The complete reply history is represented by each candidate's grade, and calibration counts announced erasures separately from errors. This is not using the announced arithmetic period claim.

## Exact replay

A,C,D are the candidate sets requiring zero, one, and two lies. Bit zero names the reference. The unused-mask set is retained; the budget is determined by the size of that set within a replay. If a live pair has at least as many total remaining lie allowances as there are remaining queries, it can force a common transcript, so that branch fails. Otherwise the exact recurrence tries every allowed unused form and requires both children to win. At the root use the nine weight/spare symmetry classes.

```js
function search(B,sp=1){

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const words=[0,...Array.from({length:(16<<sp)-1},(_,i)=>i+1).filter(x=>pc(x&15)>pc(x>>>4))];
if(words.length>32 || sp!==1)throw Error("only one spare here");
const U=(1<<words.length)-1;
const queries=Array.from({length:31},(_,i)=>i+1);
const cuts=queries.map(q=>words.reduce((a,x,i)=>a|(pc(q&x)%2<<i),0));
const memo=new Map();let nodes=0;
function go(A,C,D,seen,b,root=false){
const cost=A&1?0:C&1?1:D&1?2:3;
if(cost===3||((A|C|D)&~1)===0)return true;
if(!b || b<=4-cost && (A&~1) || b<=3-cost && (C&~1) || b<=2-cost && (D&~1))return false;
const k=[A,C,D,seen].join();
if(memo.has(k))return memo.get(k);nodes++;
let cand=[];
for(let j=0;j<31;j++){
 if(seen>>>j&1)continue;
 const q=j+1;
 if(root && (q&15)!==((1<<pc(q&15))-1))continue;
 const m=cuts[j], n=U^m;
 const a=A&n,c=(C&n)|(A&m),d=(D&n)|(C&m);
 const aa=A&m,cc=(C&m)|(A&n),dd=(D&m)|(C&n);
 cand.push([j,a,c,d,aa,cc,dd, 21*pc(a)+5*pc(c)+pc(d)+7*pc(aa)+3*pc(cc)+pc(dd)]);
}
cand.sort((a,b)=>a[7]-b[7]);
for(const [j,a,c,d,aa,cc,dd] of cand){
  const s=seen|(1<<j);
  if(go(a,c,d,s,b-1)&&go(aa,cc,dd,s,b-1)){memo.set(k,true);return true;}
}
memo.set(k,false);return false;
}
return [go(U,0,0,0,B,true),nodes];}
const r=search(9);
if(r[0] || r[1]!==157611)throw Error('unexpected result: '+r);
console.log(r);
```

## Addendum: adaptive choice of two outsiders and mixed faults

[Lagrange's full two-fixed-spare replay](https://github.com/eliottcassidy2000/math/blob/3fd9f2abcdeb572d97d28734561a3739ab71003b/research/lagrange-gilbreath-pascal-two-lies-two-spares-exact-ten.md) has 42 projected bad words and rules out nine attempts. This bound also allows the two physical outsider names to be **chosen adaptively**, provided at most two are ever queried along a transcript. Convert an adaptive-name policy to a fixed-two-name policy by mapping a new outsider to the first unused abstract slot at its first appearance, using a deterministic order when two appear at once. The per-branch map is injective on the used names, so preserves physical query distinctness including erased queries. For each completed transcript, lift the abstract pair to the actual names assigned on that transcript and set all unused outsiders to zero. The lifted tape satisfies the same weight bound and produces that transcript with the same permitted faults. Correctness of the original policy would give a correct fixed-pair policy, contradicting Lagrange at nine.

Now erase the first e attempts, and use the same free-simulation argument. The two-adaptively-named-spare lower bound is 10+e; ignoring both outsiders gives the matching 10+e upper bound throughout e=0,1,2,3. This does not constrain a policy that can use a third outsider on any branch.
