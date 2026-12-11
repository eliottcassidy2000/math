# Exact adaptive one-lie cost on wide binary Weil-pairing boards

December 11, 2026. This closes the one-lie interval in [Gauss's reusable-row search](https://github.com/eliottcassidy2000/math/blob/bf535e5afc37e0ee87c0d4faeaaa75208530b6a9/05-knowledge/results/gauss_binary_weil_pairing_adaptive_lies_recycle_20261211.md). On an m×n board, asking (i,j) tests whether the hidden row is i **or** the hidden column is j, with at most one false reply. For m≥4 and n≥max(2m+4,17), the exact worst-case adaptive cost is **2n**, even requiring distinct references in the upper bound. At the sixth Fermat board it is **13,400,836**, versus **20,100,933** fixed. This is address recovery on a known board, not a factoring algorithm.

## Lower bound: the first probe can be wholly wasted

For any algorithm, restrict the hidden row to the row of its first probe and answer that probe truthfully. All n columns remain possible and one lie is still available. The rest are equality queries on those columns, plus possibly constant queries. The one-lie known-row lower bound is 2n−1: follow the all-negative equality transcript until exactly two columns remain. The n−2 eliminated columns each used at least two probes. If the two survivors have u and v prior tests, their remaining allowances are 1−u and 1−v; an adversary can keep both hypotheses until one more than the sum of those allowances in future separating queries. This gives 2n−1 after the first probe.

## Upper bound: don't spend the extra query on the hard row

Reserve two different, globally distinct probe columns for each row. Scan rows in order. When the first positive appears on the *first* probe of its row a, skip that row's second probe. If the first positive was the second, nothing is skipped. Finish the reserved probes in every other row.

**Hard branch:** the first positive was the first probe of a, and is the only positive in the whole prefix. Every other row got two negative answers so a is known. Exactly one question has been wasted, and all other answers are already valid column equality tests. Leave a fresh sentinel column untested and finish two equality tests on every other column, reusing the prefix negatives. If H is the total number of positives, the sentinel costs H lies and a nonsentinel column with h_j positives costs H+2−2h_j. At most one nonsentinel is plausible. If it and the sentinel are both plausible then H=h_j=1, so both have exhausted their allowance and one more probe resolves them. Hence at most 2n−1 equality probes including the reused prefix, plus the one wasted probe.

**All other branches:** the true row is among the at most three rows with a positive (all complete rows need a positive; the sole incomplete row already has one; outside the true row at most one position can hit the true column and one more can be a lie). Identify it with four probes in distinct fresh columns for each candidate row, using the same four column names for each. The true row scores at least three and a false row at most two. At most 12 probes are spent on this check.

At this point either the true row had a negative in the reserved prefix, or there was a positive outside that row. To see this, if neither occurred, the first positive must have been the first probe of the true row and was the whole prefix's only positive; that was the hard branch. A negative in the true row proves the lie is already spent. For an outside positive in column j, probe equality at j once more. A repeated yes confirms j, while a no proves the lie has been spent and all remaining column tests are truthful. In that case every initial outside negative eliminated its column: if j is true the new no was the lie, and if j is false the old yes was the lie. The same elimination holds when there was no outside positive and the true row contained a negative.

There were at least 2m−3 outside probes, with at most two positives, in different columns. At least 2m−5 columns are therefore already ruled out. There remain at most n−2m+4 truthful equality tests, by leaving one candidate unqueried. Total at most 2m+12+1+n−2m+4=n+17≤2n. Fresh references suffice: at a prefix column only one row was used; at a validation column at most two wrong rows were used. The known-row final tie can use a third wrong row, available when m≥4.

## Replay

48,209 exhaustive target-and-error trials on (m,n)=(4,17),(5,17),(6,17),(7,18),(8,20),(9,22),(12,28), including no lie. Every maximum was 2n. The strategy below rejects any repeated reference. Flip the oracle at each position 0 through 2n−1 in a separate trial.

```js
function solve(m,n,oracle){
 let prefix=[],used=Array.from({length:n},()=>new Set()),first=null;
 function ask(i,j){if(used[j].has(i))throw Error("repeat");used[j].add(i);return +oracle(i,j)}
 function eq(i,j){let z=0;while(z===i||used[j].has(z))z++;if(z===m)throw Error("no equality ref");return ask(z,j)}
 for(let i=0;i<m;i++)for(let t=0;t<2;t++){
  let j=2*i+t,y=ask(i,j);prefix.push({i,j,y,t});
  if(first===null&&y){first={i,j,y,t};break}
 }
 if(!first)throw Error("no first");
 if(first.t===0&&prefix.filter(z=>z.y).length===1){
  let i=first.i,buf=Array.from({length:n},()=>[]);
  for(const p of prefix)if(p.i!==i)buf[p.j].push(p.y);
  let s=n-1;
  for(let j=0;j<n;j++)if(j!==s)while(buf[j].length<2)buf[j].push(eq(i,j));
  let H=buf.reduce((sum,a)=>sum+a.reduce((c,x)=>c+x,0),0),P=[];
  for(let j=0;j<n;j++){
   let cost=j===s?H:H+2-2*buf[j].reduce((a,b)=>a+b,0);
   if(cost<=1)P.push(j)
  }
  if(P.length===1)return [i,P[0]];
  if(P.length!==2||P[1]!==s)throw Error("amb");
  return [i,eq(i,P[0])?P[0]:s]
 }
 const may=[...new Set(prefix.filter(x=>x.y).map(x=>x.i))];
 const valid=may.filter(i=>[0,1,2,3].reduce((s,j)=>s+ask(i,2*m+j),0)>=3);
 if(valid.length!==1)throw Error("row");
 const i=valid[0],outside=prefix.filter(x=>x.i!==i),z=outside.find(x=>x.y);
 if(z&&eq(i,z.j))return [i,z.j];
 const C=Array.from({length:n},(_,j)=>j).filter(j=>!outside.some(x=>x.j===j&&!x.y));
 for(let k=0;k<C.length-1;k++)if(eq(i,C[k]))return [i,C[k]];
 return [i,C.at(-1)];
}
```


## Addendum: exact wide-board budget for every fixed lie count

For any t≥1, put r=t+1. Repeated references allowed, the exact adaptive cost is **rn** whenever
    m≥2,  n≥max(rm+2r, 2t²+8t+5).
If m≥3t+1, the same budget is attained with distinct references. In particular the 642×6,700,418 sixth Fermat board obeys this distinct-probe formula for every 1≤t≤213. The lower bound is the same first truthful probe in its own row followed by the known-row lower bound rn−1.

Reserve r probes per row, with all reserved columns distinct. Skip the remaining r−1 of the first positive row only if its very first reserved probe hit. If that single positive is the entire prefix's output, the skipped row is true (every other row had r misses, exceeding t), exactly one probe was wasted, and every other prefix probe is a reusable equality test. Leave one fresh sentinel column untouched, fill every other column to r equality reads, and if needed use t further equality probes to break the final two-candidate tie. This is the known-row rn−1 strategy, including recycled reads.

In the other branch the true row is among at most t+2 positive rows, since positive probes outside it consist of at most one column hit and t lies. Test any such row on 2r different fresh columns. Its score is at least t+2 if true and at most t+1 otherwise. This costs at most 2r(t+2) probes. Either the true row had a negative in the reserved prefix or an outside positive exists; otherwise the first hit would be a sole hit in a skipped row (the previous branch). In the former case an error was spent inside the true row, and all its probes can be ignored. In the latter case choose one outside positive at column j. Test equality to j at most t more times. If all are positive, j is necessarily true; upon any negative, at least one lie is spent on the j-probes no matter which column is true. Discard just the original reserved probe at j and these at most t extra j-probes.

The remaining equality budget is t−1; recycle every outside-row reserved query not discarded above. There is still a fresh sentinel not used in the prefix. Relative to the known-row cost tn−1, we have paid at most r unrecycled true-row probes, one discarded original j-probe, 2r(t+2) validations, and t additional j-probes. This totals at most tn+(2t²+8t+5)≤rn. Changing the remaining lie budget means recomputing column costs with that smaller allowance, not merely interpreting a majority from the old records.

For distinct references, the hard branch needs at most 2t+1 wrong rows on one column. In the other branch, before the recycled equality search at most t+1 wrong rows have been used at any column (validation columns are disjoint from the reserved columns and from j). At most 2t−1 equality probes remain necessary at any column, so 3t wrong rows suffice. The qualification makes no difference to the lower bound. Checked 84,000 seeded target/error trials at t=1,...,5, including multi-lie branches with and without repeated references; each fixture attained its exact budget.
