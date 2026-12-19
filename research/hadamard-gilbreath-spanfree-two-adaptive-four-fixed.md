# Two adaptive reads repair the cap-ten frontier without a span oracle

Use the same 46-gap, third-difference frontier and 19-wheel as [the one-bit span census](https://github.com/eliottcassidy2000/math/blob/c5ffb5c51e08a9aafb1d6db9c366bf2621492c0c/research/gilbreath-frontier-one-bit-span-and-noisy-endpoint.md). The original 43 row entries are reported, with at most one wrong report across that row and all later reads. There is **no separately trusted or noisy span bit**. Additional addresses can be any named lower difference cell, original gap, or anchored prefix position, including the endpoint. These are physical-address report errors, not correlated upstream sensor failures.

- **Adaptive optimum: two extra reads.** Read the rightmost original gap and the terminal position only on the ambiguous endpoint branches, with different acceptance rules on the two transcripts.
- **Fixed mixed-bank optimum: four extra reads**, with 756 minimum banks. One bank uses the positions named by reference offsets 60 and 88, plus the last original gap and terminal position. Position-only fixed banks remain impossible, as the two short aliases are too close.

## Decision tree

The reference third row is shared by the two accepted tapes; an input report differing at two or more places cannot arise from either under one error. The potentially confusing reports are:

| Third-row report | Extra checks and acceptance rule |
| --- | --- |
| Exact reference | Read last gap and endpoint. Accept if **at least one** matches its reference. |
| Only discrepancy at 8, reported 1 | Position named by reference offset 60 must match. |
| Only discrepancy at 12, reported 1 | Positions named by 60 and 88 must both match. |
| Only discrepancy at 16, reported 1 | Position named by 88 must match. |
| Only discrepancy at 41, reported 1 | Last gap must match. |
| Only discrepancy at 42, reported 1 | Last gap and endpoint must **both** match. |

Other single-discrepancy reports do not admit an outside tape, so accept immediately. The reference last gap is 10 and its endpoint 292. The short aliases have last gap 6 and endpoint 288. The long rivals reopened at {41,42} have last gap 4 and endpoint 292.

On the exact report the short aliases have already spent their error, while an accepted tape can still misreport one check. At discrepancy 42 the accepted hypotheses have spent their error, the short aliases may have one still available, and the long rivals have spent it. The read pair handles all three cases. At discrepancy 12 the two early edits are independent and both checks are reliable under every surviving explanation. No single adaptive read works after the exact transcript: compare either reference tape to its corresponding short alias, and a single lie on the reference can imitate whatever the alias reports at that next address.

## Fixed-bank lower bound and replay

From the nine tapes in the linked census, each short alias has a paired reference that differs only in the last indexed entry of each of the four allowed families: original gaps, first differences, second differences, and prefix positions. At least two of these four addresses are necessary (one row difference needs two more differences). Separately the single interior shift at reference 60 and the three-position shift 88→82, 96→88, 100→96 each need one distinguishing read. Their support sets are disjoint from each other and from the four last-index addresses. This proves the four-read lower bound. The bank above works: its early sites hit both early changes, the final gap hits the long last-block rivals, and the final gap plus endpoint hit both short aliases.

To replay the count, run the linked census through the definition of F, then enumerate as follows.

```js
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const forms=[t=>diff(t.z),t=>diff(diff(t.z)),
             t=>diff(diff(diff(t.z))),t=>t.z.slice(1)];
const T=F.filter(t=>!t.bad.length), G=F.filter(t=>t.bad.length);
const obligations=T.flatMap(t=>G.map(v=>[t,v,3-v.bad.length]));
const full=(1<<obligations.length)-1;
const twice=obligations.reduce((m,a,i)=>m|((a[2]===2?1:0)<<i),0);
const masks=forms.flatMap(f=>f(T[0]).map((_,i)=>obligations.reduce(
  (m,[t,v],k)=>m|((f(t)[i]!==f(v)[i])<<k),0))).filter(Boolean);
let count=0;
function scan(j,depth,seen,seenTwice){
  if(depth===4){count+=+(seen===full&&(seenTwice&twice)===twice);return;}
  for(let i=j;i<masks.length;i++){
    const b=masks[i]; scan(i+1,depth+1,seen|b,seenTwice|(seen&b));
  }
}
scan(0,0,0,0);
if(count!==756)throw Error(count);
```

This recognizes a class of wheel-admissible gap tapes, not a consecutive-prime block. It replaces an assumed span bit by locally triggered physical checks; it does not claim to estimate adjacency from finite congruence data.
