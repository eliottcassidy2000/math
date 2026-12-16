# Exact odd-distance charges on two widened aperture plateaus

The [distance-8h staircase](./collatz-widened-distance-eight-complete-aperture-staircase.md) and [independent frontier](./collatz-widened-exact-all-apertures-at-distance-8h.md) give both boards' aperture thresholds when d is a multiple of eight. At two earlier plateaus we can now give **exact read counts at every distance**. Let p denote 242 times the squared limiting radius normalized by the least order. For d≥2:

| Allowed limiting phase parameter | Exact minimum for distance d |
|---|---:|
| 4752≤p<5082 | 6d for even d; 6d+1 for odd d |
| 5616≤p<6048 | ceil(31d/6) for even d; ceil((31d+5)/6) for odd d |

Distance one needs ten, by rank and the available singleton masks. These are separate aperture plateaus, not a count formula for all phases or a fixed-gap factor-stock result.

## The charge that even distances do not pay

At each plateau keep the weighted cut list from its distance-8h proof, scaled so every allowed mask costs at most 6. Total cut weights are 36 and 31, respectively. For a bank of n reads, let sigma be the XOR of every chosen support mask, retaining multiplicities. For any named difference v the parity of its answer weight is the dot product of v with sigma. If d is odd, every cut with dot product zero must gain at least one distance unit. The least total weight of those cuts over all 1,024 signatures is 6 in the first plateau and 5 in the second. For the second plateau exactly six signatures attain five: 943, 959, 999, 1007, 1015 and 1023. Therefore

    6n ≥ (sum of cut weights)·d + (required surcharge if d odd).

The cut checks are made against every mask appearing before the next breakpoint, so the lower bound persists over the whole interval, not just at the first phase.

## Integer attainment and physical products

At 4752 the distance-two and distance-three seeds cost 12 and 19. Add the distance-two seed as often as needed. At 5616 the six seeds at d=2,…,7 cost 11,17,21,27,31,37 respectively. The distance-six seed costs exactly 31, so append it repeatedly while staying in the same residue class of d modulo six. This supplies precisely the displayed rounded bounds. The code verifies every seed against all 1,023 nonzero differences. The masks of each seed occur already at the left endpoint of its plateau. Refactor the final finite multiset with the [common widened square-root lift](./collatz-widened-centered-all-supports-square-root-lift.md), which gives separate products even for repeated masks and an arbitrarily close limiting radius. No reuse of a potentially bad cell is involved. The phase sweep itself is replayed in the cited distance-8h notes.

```js
const P=[[1,242],[16,252],[8,297],[32,312],[256,352],[64,432],[2,462],[4,572],[128,672],[512,792],[144,2016],[520,2376],[18,2772],[80,3024],[768,3168],[36,3432],[257,3872],[10,4158],[260,4576],[72,4752],[584,4752],[3,5082],[530,5544],[96,5616],[208,6048],[5,6292],[9,6534],[48,6552],[258,7392],[386,7392]], B=[[4752,2,12,[[1,1],[32,1],[64,1],[128,1],[512,1],[144,1],[18,1],[36,1],[257,1],[10,1],[260,1],[584,1]]],[4752,3,19,[[1,1],[32,2],[2,1],[128,2],[144,1],[520,1],[18,1],[80,1],[768,1],[36,1],[257,2],[10,1],[260,2],[72,1],[584,1]]],[5616,2,11,[[64,1],[128,1],[144,1],[36,1],[257,1],[260,1],[72,1],[584,1],[3,1],[530,1],[96,1]]],[5616,3,17,[[1,1],[128,2],[144,1],[80,1],[768,1],[36,2],[257,1],[10,1],[260,2],[72,1],[584,1],[3,1],[530,1],[96,1]]],[5616,4,21,[[1,1],[128,2],[144,2],[80,1],[768,1],[36,2],[257,1],[10,1],[260,2],[72,1],[584,2],[3,2],[530,1],[96,2]]],[5616,5,27,[[1,1],[32,1],[4,1],[128,3],[144,2],[520,1],[80,1],[768,1],[36,2],[257,2],[10,1],[260,2],[72,2],[584,1],[3,2],[530,2],[96,2]]],[5616,6,31,[[1,1],[8,1],[128,3],[512,1],[144,3],[520,1],[18,1],[36,3],[257,3],[10,1],[260,3],[72,1],[584,2],[3,2],[530,2],[96,3]]],[5616,7,37,[[1,1],[8,2],[32,1],[4,1],[128,4],[144,3],[520,1],[80,1],[768,1],[36,3],[257,3],[10,1],[260,3],[72,1],[584,2],[3,3],[530,3],[96,3]]]], D=[[4752,5082,[[1,6],[2,3],[4,3],[32,3],[36,3],[64,3],[72,3],[128,6],[512,3],[522,3]],6,6],[5616,6048,[[1,4],[2,1],[4,3],[8,2],[16,1],[32,3],[36,1],[64,1],[72,1],[128,5],[144,1],[256,2],[512,2],[520,1],[522,1],[871,1],[879,1]],6,5]];
const par=v=>{v^=v>>8;v^=v>>4;v^=v>>2;v^=v>>1;return v&1};
const dot=(v,W)=>W.reduce((s,[a,w])=>s+w*par(v&a),0);
for(const [p,q,W,s,c] of D){
 const slope=W.reduce((n,x)=>n+x[1],0);
 if(s!==6||slope!==(p===4752?36:31)||P.some(([a,t])=>t<q&&dot(a,W)>s))throw Error("dual");
 let lo=Infinity, arg=[];
 for(let x=0;x<1024;x++){
  const d=slope-dot(x,W);if(d<lo){lo=d;arg=[];}if(d===lo)arg.push(x);
 }
 if(lo!==c||(p===5616&&arg.join()!=="943,959,999,1007,1015,1023"))throw Error("parity");
}
for(const [p,d,n,B0] of B){
 const W=D.find(x=>x[0]===p),s=W[2].reduce((n,x)=>n+x[1],0);
 if(n!==Math.ceil((s*d+(d%2)*W[4])/6)||B0.reduce((u,x)=>u+x[1],0)!==n||
    B0.some(([a])=>!P.some(([b,q])=>a===b&&q<=p)))throw Error("bank");
 for(let v=1;v<1024;v++)if(dot(v,B0)<d)throw Error("distance");
}
```

Thus the one exceptional fractional slope of the distance-8h profile also has a precise odd-distance correction. The surcharge comes from parity of an entire incidence codeword, not an extra cost imposed by factorization.
