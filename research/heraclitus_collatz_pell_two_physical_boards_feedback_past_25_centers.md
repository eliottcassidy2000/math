# Feedback saves a physical read beyond the 25 Pell reflection centers

[Viete's fault budget](https://github.com/eliottcassidy2000/math/blob/17bc6a7b0c2197c36af58fbe0b1df8ba4c7ecd7a/research/collatz-folded-pell-reads-sharp-adversarial-error-and-erasure-budget.md) uses distinct effective centers. The two [branch-blind shifted boards at 199 and 601](https://github.com/eliottcassidy2000/math/blob/a0da43f3f9654f248487dd25378d7e1cf18b4080/research/collatz-pell-two-blind-raw-boards-199-601-recover-branch.md) give two physically distinct copies of each of q=25 centers. Each physical evaluation is available once; faults are arbitrary wrong reports or flagged erasures, not failures of an entire board. The target is the branch *and* the exponent digit mod 25, not the independent fine addresses at the two local primes.

**With 12 to 20 lies and no erasures, the exact adaptive costs are 26,28,…,42; the exact fixed costs are 27,29,…,43.** The adaptive cost remains 2t+2 even after exhausting the 25 effective centers, because it chooses which physical copies to use. See the extension below for 19 and 20; this does not classify 21–23. [Riemann independently obtained the two-batch result through 18](https://github.com/eliottcassidy2000/math/blob/5ad0bffae140c2bff7d66995409f65b7225adacb/research/collatz-pell-branch-blind-first-repeat-feedback-saving.md); the new part here is the progressive selection and saturated first copy.

Write the two branches as disjoint copies of Z/q. Read c pairs even i with odd c−i and is injective on either branch; output names on the physical boards do not need to agree. For lie budget t and flagged erasure budget s, set D=2t+s+2. The same adaptive/fixed separation, with respective costs D and D+1, holds whenever q<D≤2q−1, q−s>t, and
```
D−q ≤ q − floor((q−s)/(q−s−t))².
```

1. Read one physical copy of each center. If e≤s entries are erased, m=q−e replies remain. Each viable phase must agree with at least m−t of them. The number of viable phases per branch is at most floor(m/(m−t)): every reply agrees with at most one phase in that branch. This is at most floor((q−s)/(q−s−t)).
2. Forbid the centers matching a viable opposite-branch pair. There are at most the square of the displayed bound. Take D−q second copies at other centers. Two viable phases can now agree on at most one coordinate of their full true read strings: none on the same branch, and at most their one matching center in the first bank on opposite branches. They differ on at least D−1−s=2t+1 nonerased entries. Two t-lie budgets cannot explain that.
3. For the adaptive lower bound, answer the first read by any matched pair. On at most D−2 additional queries split disagreeing replies between two t-lie budgets and s erasures, regardless of feedback. Both hypotheses remain possible. A fixed bank of size D repeats a center, creating a pair differing on only D−2=2t+s coordinates. This is insufficient; at size D+1 every pair differs in at least D−1 because each center is used at most twice. The full bank itself has distance 2q−2; if 2t+s reaches that, no adaptive protocol can separate a pair disagreeing at only that many physical positions even if the whole bank is available.

At q=25, t=18, s=0 there are at most three viable phases per branch, leaving at least sixteen safe centers, more than the thirteen additional copies required. All smaller t≥12 also meet the inequality.

## Small exact checks

```js
function replay(q,t){
 const D=2*t+2,S=Array.from({length:2*q},(_,i)=>i);
 const mod=x=>(x%q+q)%q, label=(x,c)=>x<q?x:mod(c-(x-q));
 let checked=0;
 function walk(v){
  if(v.length<q){for(let k=0;k<=q;k++)walk(v.concat(k));return;}
  const C=S.filter(x=>v.reduce((z,y,c)=>z+(label(x,c)!==y),0)<=t);
  if(!C.length)return;
  const ban=new Set();
  for(const x of C)for(const y of C)if(x<q&&y>=q)ban.add(mod(x+y-q));
  const first=Array.from({length:q},(_,i)=>i);
  const extra=first.filter(c=>!ban.has(c)).slice(0,D-q);
  if(extra.length!==D-q)throw Error("physical budget");
  for(const x of C)for(const y of C)if(x!==y&&first.concat(extra).filter(c=>label(x,c)!==label(y,c)).length<=2*t)throw Error("distance");
  checked++;
 }
 walk([]);return checked;
}
if(replay(3,1)!==42||replay(5,2)!==2610)throw Error("transcript count");
for(let t=12;t<=18;t++)if(2*t+2-25>25-Math.floor(25/(25-t))**2)throw Error("range");
```

Here the extra symbol q stands for any response matching no branch: all such symbols update the candidates identically. Small-board tests enumerate all first transcripts without erasures. The general erasure bound follows from the counting proof above.

## Extending the adaptive range to 19 and 20 lies
There are no erasures in this extension. After r nonerased reads, every viable phase has at least r−t agreements. As before, each branch has at most K(r)=floor(r/(r−t)) candidates. Instead of fixing all second copies at once, recompute the excluded pairing centers after *every* answer. A potential final pair is necessarily still viable on every prefix. Therefore choosing a center that does not match any current viable pair never adds a second agreement for any final pair. There are at least 25−(r−25)−K(r)^2 unused safe copies. Direct substitution gives a positive number for all 25≤r<40 when t=19, and for all 26≤r<42 when t=20.

Only r=25,t=20 remains. If fewer than five phases are viable on either branch, there are at most twenty excluded centers and a safe copy exists. Otherwise there are five viable phases on both branches. Each has exactly five agreements, since there are just 25 replies and each branch's agreements are disjoint. Choose any center whose original response pairs two viable phases (all original replies must do so in this saturated case), and read its second copy. If it again reports the pair's true label (using the second board's naming), those two are the only viable phases: both have six agreements after 26 reads and every other phase has at most five. They have spent all twenty lies; one different center resolves them. If the second reply is different, the original pair cannot explain the complete transcript of 42 replies under both fault budgets: it would disagree genuinely on 40 positions, and on the repeated coordinate it would cost *one additional error for each phase*. No other pair can get two true agreements from that first repeat. Resume safe progressive choices; the final pair argument then applies. This proves 42 adaptive versus 43 fixed for t=20. The argument leaves 21–23 open.

```js
for(let t of [19,20]) for(let r=t===19?25:26;r<2*t+2;r++){
 const K=Math.floor(r/(r-t));
 if(25-(r-25)-K*K<1)throw Error("out of safe copies");
}
```
