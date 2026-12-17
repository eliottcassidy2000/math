# Mixed sensors recover the width-thirteen Gilbreath depth despite one lie

Two allowed physical sensors: T_i reads one threshold bit at slot i (threshold chosen from the reported record), and S_ij reads one Boolean comparison of slots i,j (one sensor per unordered pair, with no reread). A threshold and a comparator are distinct sensors even if they use the same gap. The model is the pinned four-gram wheel problem at width 13; each tape can use separate starts. With fixed addresses, the sharp budgets are **3 for one flagged erasure and 5 for one unflagged wrong reply**. With record-chosen addresses the sharp budgets are **2 and 3**, respectively.

* Fixed erasure bank: T_9 and strict comparisons (4,8), (5,9). Gap 9 always differs; the two strict comparisons separate all ambiguous pairs.
* Fixed wrong-reply bank: T_5, T_9, strict comparisons (4,8), (5,9), and the **equality** comparison (5,7). The distance between answers on different depths is at least three. Equality matters to this bank: replacing the equality test with a strict comparison in either direction does not give this certificate.
* Record-chosen: when the depth is ambiguous there are exactly two candidate words. Choose two distinct differing gaps (the shared multiset forces at least two) and a comparison that differs (otherwise their weak orders and multiset would determine the same word). The three reads distinguish the two candidates three ways. Two reads suffice against an erasure; three correct one possible lie. One cannot improve either budget even with feedback, by erasing the only read or giving one reply consistent with each candidate.

The two sharp fixed obstructions are these pairs, in half-gap units:
```
1 2 4 8 16 2 4 8 31 2 4 8 1
1 2 4 8 31 2 4 8 16 2 4 8 1

1 2 4 8 10 8 10 8 9 10 8 10 3
1 2 4 8 10 8 9 10 8 10 8 10 3
```
The first pair fails at depth 6 versus 4. Its only separating sensors are T_5, T_9, S_5,9, since 16 and 31 trade places above every other letter. The second pair fails at 8 versus 6. Of these three sensors only T_9 distinguishes it: the sign at (5,9) compares 10 with either 9 or 8, and gap 5 is constant. Thus correcting one lie forces all three sensors from the first pair and at least two additional ones from the second. For one flagged erasure a two-sensor bank would need both sensors to separate both records, but their distinguishing sets meet in only T_9. Checking each tape separately modulo 3,5,7,11,13 certifies wheel admissibility, since there are 14 sites, and mod 2 is automatic. The examples share their record within each pair, not across pairs. No actual prime realization or conjecture proof is claimed.

## Replay for the upper bound

Take the 36 live templates K defined in [the fixed-comparison proof](https://github.com/eliottcassidy2000/math/blob/02d4e26671074f28fce577dc11fd76442e6c1aaf/research/gilbreath-width-thirteen-sharp-two-fixed-comparisons.md). As there, bounded values are assigned the same integer at every prime. Free values above the largest fixed letter may use different residues in the wheel tests, an overcount. The replay checks distance at least 3 for the five-sensor bank and at least 2 for the three-sensor bank. It visits 100 feasible order-and-bounded-assignment rows.

```js

function comparisonBanks(K){
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]]}
const probes=[[3,7,-1],[4,8,-1],[4,-1,0],[8,-1,0],[4,6,0]];
const scores=[];
for(const [a,b,V,j] of K)for(const o of perm(V.map((_,i)=>i))){
 const fixed=o.map((x,i)=>[V[x],i]).filter(z=>z[0]!=null);
 if(fixed[0][0]-1<fixed[0][1]||fixed.some(([v,i],l)=>l&&v-fixed[l-1][0]<i-fixed[l-1][1]))continue;
 const rank=V.map((_,i)=>o.indexOf(i));
 const read=(w,[i,j,d])=>Math.sign(rank[w[i]]-rank[w[j]])===d;
 const signal=probes.map(p=>p[1]<0?a[p[0]]!==b[p[0]]:read(a,p)!==read(b,p));
 const Z=V.slice();
 function candidates(i,lower){
  if(i===o.length||!o.slice(i).some(k=>V[k]!=null)){
    if(![3,5,7,11,13].every(p=>wheel(p)))return;
    scores.push(signal); return;
  }
  const k=o[i];if(V[k]!=null){if(V[k]>lower)candidates(i+1,V[k]);return;}
  const upper=V[o.slice(i+1).find(k=>V[k]!=null)];for(let x=lower+1;x<upper;x++){Z[k]=x;candidates(i+1,x)}Z[k]=null;
 }
 function wheel(p){
  const R=Z.map(x=>x==null?-1:x%p);function ok(w){let t=0,h=1;for(let x of w){t=(t+R[x])%p;h|=1<<t;}return h!==(1<<p)-1}
  function rec(i){if(i===R.length)return ok(a)&&ok(b);if(R[i]>=0)return rec(i+1);for(let r=0;r<p;r++){R[i]=r;if(rec(i+1)){R[i]=-1;return true}}R[i]=-1;return false}
  return rec(0);
 }
 candidates(0,0);
}
if(!scores.length||scores.some(b=>b.filter(Boolean).length<3||![b[0],b[1],b[3]].filter(Boolean).slice(1).length))throw Error("distance");
return scores.length;
}

```
