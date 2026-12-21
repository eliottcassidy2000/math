# Feedback improves the seven-panel mod-3 certificate

Use [the five checked minimal wrong-apex supports](https://github.com/eliottcassidy2000/math/blob/e1d231545f257027b26fa946a2de90aaa1b35eec/research/erdos-gilbreath-seven-panels-exact-two-mod3-reads.md). Each coordinate is a named residue, no physical rereads, and zero denotes agreement with the planted transcript. This is the same planted certificate, not apex recovery for arbitrary actual inputs or an infinite Gilbreath result.

With only flagged erasures, the exact adaptive budgets for 0,1,2,3 erasures are 2,4,5,7 attempts. Four erasures are impossible. With one wrong reply and no erasure the budget lies in **[6,7]**, improving the fixed 8; with one wrong and one erased reply it lies in **[8,9]**, improving fixed 12. Two erasures together with one wrong reply are impossible even adaptively: erase two positions of the four-site minimal support and split its remaining two disagreements between the two transcripts. Outside those four sites the planted tape and that rival agree.

## Two bounding games

For a lower bound, allow as true inputs only the planted tape and one checked rival for each of the five exact supports. Every query outside their union sees identical answers, so it can be omitted even with faults. For an upper bound, enlarge the bad language to all supersets of each minimal support. This over-approximates all raw tapes giving a wrong apex. A zero reply costs one mismatch for a rival whenever the queried position belongs to its required support; a one reply costs none, because an arbitrary extra one is allowed. In the lower game, a one costs a mismatch if the site is outside that rival's exact support. An erasure costs neither side a mismatch. Once the planted transcript is inconsistent, reject it; once no rivals remain, certify it. This interval calculation does not assume that every superset is physically realizable. Without lies the only non-erased replies on a planted-compatible branch are zero, making the two games identical.

## Exact replay

Bits 0 through 4 name the supports in source order. Groups with equal membership masks have interchangeable physical sites in both bounding games. The state records remaining group counts, available erasures, planted mismatch allowance, and live rivals with respectively zero or one mismatches. A value at least 99 means no separating tree exists with this bank. Here the bank consists of every site in a minimal support; the upper game is allowed to ignore other sites.

```js
const T=[1,2,4,10,14,16,24,30], cap=[6,2,1,2,2,4,1,1];
function solve(e,s,up){
 const M=new Map(),n=31;
 function f(c,l,a,m0,m1){
  if(a<0 || !(m0|m1))return 0;
  const key=c.join('')+':'+[l,a,m0,m1].join(',');
  if(M.has(key))return M.get(key);
  let best=99;
  for(let j=0;j<c.length;j++)if(c[j]){
   c[j]--;
   const step=(hit,aa)=>e===0?f(c,l,aa,m0&~hit,0):f(c,l,aa,m0&~hit,(m1&~hit)|(m0&hit));
   let v=step(T[j],a);
   if(v+1<best){
    v=Math.max(v,step(up?0:n^T[j],a-1));
    if(l&&v+1<best)v=Math.max(v,f(c,l-1,a,m0,m1));
    best=Math.min(best,v+1);
   }
   c[j]++;
  }
  M.set(key,best);return best;
 }
 return f(cap.slice(),s,e,n,0);
}
for(const e of [0,1])for(const s of [0,1,2,3])
 console.log(e,s,solve(e,s,false),solve(e,s,true));
```

Every feasible minimax query is chosen from a remaining distinct coordinate; every feasible answer is covered by its branch. Conversely no skipped leaf could still confuse a viable planted transcript with a viable rival. This proves the exact erasure column and the stated one-lie bracket.
