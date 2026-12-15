# The budget-optimal mod-17 bank has a real timing cost

Use the eight-state exact-present fiber in the [antipodal transition](fermat-equal-present-two-lag-sharp-antipodal-transition.md) and allow at most one report at each positive integer lag. All reports stop at normalized digit seven; the present fiber is trusted. The optimal total-report budget from the [untimed feedback game](ramanujan_fermat_antipodal_adaptive_one_shallow_exact_total.md) is 2f+q+2, with f arbitrary wrong reports and q flagged erasures. Earliest deadlines at that budget are:

```
 wrong   erasures   reports   any depths≤7   ≤1 digit-five and ≤reports−1 digit-seven
   0         0          2           2                        3
   0         1          3           3                        5
   0         2          4           6                        7
   1         0          4           6                        7
   1         1          5           7                        9
   1         2          6          10                       11
   2         0          6          10                       11
   2         1          7          11                       13
   2         2          8          14                       15
```

In particular the four-total, three-deep solution for one wrong reply needs until lag seven when it must use a digit-five preliminary; if four deep reports are allowed it can finish at lag six with the same total. A deep read is allowed to be a poor phase: its cost is based on the digit requested, not whether it separates. No assertion for larger f,q is made here.

## Verified partitions, before minimax

For these short horizons, q_lag=4^lag modulo 17 repeats 4,16,13,1. Through digit five, a report names the antipodal pair at odd lags and is constant at even lags. Through digit six, every lag up to 15 names the pair: the quadratic term has coefficient proportional to q_lag²−1, with valuation zero for odd lag, one for even lag in this range (ord_17(4)=4, v_17(4^4−1)=1, and LTE). The four leading squared residues are distinct. No antipodal pair splits before digit seven. At digit seven, phases 4,16,13 fail on three different antipodal pairs (in the same order), each distinguishing every other one. Phase 1 still ties every pair. These facts follow from the quadratic term and the antipodal cubic test in the source. They specify each information partition; symbol names can be independently relabeled at each query. The fourth pair is split by every nonidentity phase. Lower digits only coarsen these partitions. For unrestricted depths, querying digit seven at a chosen lag dominates any shallower query at that lag: truncate the reply to simulate the shallower policy, never increasing the number of errors. Depth five in the last column can be skipped if ineffective, and it may occur at any chosen lag, not necessarily first.

## Exact finite recurrence

Store the capped mismatch counts (f+1 is eliminated) for all eight states. A skipped lag advances time. For a read to be winning it must win after each valid symbol and after an erasure when the budget allows it. Invalid symbols add a mismatch to every candidate and are dominated by any valid reply. The recursion uses no trusted shallow answer. Its exhaustive replay is:

```js
function solve(H,N,f,q,limited){
 const mem=new Map();
 function go(i,n,e,s,g,v){
  if(v.filter(z=>z<=f).length<=1)return true;
  if(i>H||!n)return false;
  const key=[i,n,e,s,g,...v].join();
  if(mem.has(key))return mem.get(key);
  let win=go(i+1,n,e,s,g,v);
  for(const mode of (limited?[0,1]:[1])){
   if(win)break;
   if(mode?!g:(!s||i%2===0))continue;
   const b=i%4-1;
   const t=Array.from({length:8},(_,x)=>mode&&i%4&&(x>>1)!==b?8+x:x>>1);
   let yes=!e||go(i+1,n-1,e-1,s-(1-mode),g-mode,v);
   for(const y of new Set(t))if(yes)yes=go(i+1,n-1,e,s-(1-mode),g-mode,
       v.map((z,x)=>Math.min(f+1,z+Number(t[x]!==y))));
   win ||= yes;
  }
  mem.set(key,win);return win;
 }
 return go(1,N,q,limited?1:0,limited?N-1:N,Array(8).fill(0));
}
for(const [f,q,u,d] of [[0,0,2,3],[0,1,3,5],[0,2,6,7],[1,0,6,7],[1,1,7,9],
                      [1,2,10,11],[2,0,10,11],[2,1,11,13],[2,2,14,15]]){
 const N=2*f+q+2;
 if(!solve(u,N,f,q,false)||solve(u-1,N,f,q,false)||
    !solve(d,N,f,q,true)||solve(d-1,N,f,q,true))throw [f,q];
}
```

These are short calendar-of-lag deadlines for a local phase model, not a statement about rational parents or permanently invisible inversion bits.
