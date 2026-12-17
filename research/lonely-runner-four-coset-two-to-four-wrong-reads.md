# Two to four wrong reports in the four-coset probe seam

Extend the [one-wrong-report result](https://github.com/eliottcassidy2000/abstract-structures/blob/d2308e0d6927922b6d6027c9955a79864bcde753/research/lonely-runner-four-coset-noisy-physical-probes.md) and [noiseless adaptive budgets](https://github.com/eliottcassidy2000/math/blob/b14a5298c6064b0ed5106bb61d9cbcb84e436f8a/research/lonely-runner-four-coset-seam-adaptive-four-probes.md). Rereads are allowed, and errors are adversarial substitutions.

|Maximum wrong reports|Adaptive decision|Adaptive count|Fixed decision|Fixed count|
|--:|--:|--:|--:|--:|
|0|4|4|6|8|
|1|9|9|18|24|
|2|14|14|30|40|
|3|19|19|42|56|
|4|24|24|54|72|

The adaptive entries were independently replayed through four. [The concurrent all-error proof](https://github.com/eliottcassidy2000/math/blob/da643a396318deaea597eb49903fad74d5ea1767/research/lonely-runner-four-coset-adaptive-physical-seam-with-one-error.md) proves the formula 5e+4 for every e. At every positive tested error budget, all first probes except 02 and 13 are optimal for both targets. Thus allowing noise changes which first read is optimal for counts, not just the total budget. Note that the third/fourth-error fixed banks need not repeat the same optimal noiseless bank; repetitions may be divided within each interchangeable pair.

**Fixed budget, all e:** the exact distance requirement is 2e+1, counting repeats. The [disjoint discrepancy groups](https://github.com/eliottcassidy2000/math/blob/7041e14071dba5f733da3d323ff5a248ae57127f/research/lonely-runner-four-coset-seam-physical-probe-budgets.md) each occur as the entire disagreement support of an actual pair. Thus each group needs at least 2e+1 total visits. The lower bound is met by repeating any optimal noiseless bank 2e+1 times. In fact any split of those 2e+1 visits within each group works: every nonempty disagreement set must contain an entire mandatory group, since otherwise a choice of one position per group could miss it, contrary to the verified characterization of noiseless banks. There are (2e+2)^4 optimal fixed decision banks and (2e+2)^2 optimal fixed count banks.

**Adaptive replay:** generate and deduplicate the seven Boolean and seventeen count rows as in the noiseless source. A state holds disjoint masks S_j of candidate rows with exactly j inconsistencies against the observed reports. For a response whose truthful row set is V, update S_j to (S_j & V) | (S_(j-1) & ~V). Responses outside the truthful alphabet can be ignored: at a fixed probe they spend one lie for every candidate, a subset layerwise after aligning remaining budgets by domination with any given truthful-symbol branch (each row then has at least as much budget). If two candidates have a combined remaining lie allowance of at least d, an adversary can keep both alive for d more reads: on a disagreement spend a lie of either candidate with budget left. This pruning is optional but useful in the replay. The recursion certifies its own termination by the read limit, not by self-indexing.

```js
function budget(U,e) {
  const T=(1<<U.length)-1;
  const B=U[0].map((_,j)=>[...new Set(U.map(a=>a[j]))].map(x=>
    U.reduce((m,a,i)=>m|(x===a[j]?1<<i:0),0)));
  const memo=new Map(), init=[T,...Array(e).fill(0)];
  const child=(s,v)=>s.map((x,j)=>(x&v)|((s[j-1]??0)&~v));
  function go(s,d){
    const u=s.reduce((a,b)=>a|b,0);
    if(!(u&(u-1)))return true;
    if(!d)return false;
    const best=[];
    for(let j=0;j<=e&&best.length<2;j++)
      for(let x=s[j];x&&best.length<2;x&=x-1)best.push(e-j);
    if(d<=best[0]+best[1])return false;
    const k=[d,...s].join();
    if(memo.has(k))return memo.get(k);
    const yes=B.some(ls=>ls.every(v=>go(child(s,v),d-1)));
    memo.set(k,yes);return yes;
  }
  for(let d=0;;d++)if(go(init,d))
    return [d,B.flatMap((ls,i)=>ls.every(v=>go(child(init,v),d-1))?[i]:[])];
}
```

These are read budgets on a four-coset tensor, not Lonely Runner proof bounds.
