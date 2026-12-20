# Sharp distinct-run alias minima at all remaining run counts

[Neményi's construction](https://github.com/eliottcassidy2000/math/blob/6c67b33993377d6fddc16f71a308888827c732e3/research/nemenyi-gilbreath-distinct-run-parity-alias-triangular-minima.md) attains the smallest even triangular total for 3–10 distinct separated runs on a cyclic 128-site phase killed by 110 XOR differences. The same lower bound is sharp at **11, 12, 13 and 14** runs, with minima **66, 78, 92 and 106** changed sites per phase. Fifteen is impossible even without the parity check: 15 distinct positive runs use at least 120 sites and their separating cyclic gaps require 15 more.

The earlier lower bound still applies: distinct positive widths cost at least the triangular number, and the depth-110 kernel has even phase weight. The following explicit certificates meet it. Each record lists [number of runs, cyclic run widths, cyclic zero-gap widths]; start its first run at address zero.

```js
const cases=[[11,[5,11,1,2,9,8,10,7,6,3,4],[5,5,4,4,4,7,3,11,9,4,6]],[12,[9,11,6,2,10,3,8,7,5,1,4,12],[4,4,4,2,3,7,4,2,6,5,5,4]],[13,[1,6,4,2,7,14,10,5,3,11,9,8,12],[1,3,1,3,3,7,2,4,2,2,4,1,3]],[14,[13,3,8,2,9,7,15,10,11,6,5,4,1,12],[1,2,1,1,2,1,2,2,2,1,3,1,2,1]]];
const minima=[66,78,92,106];
for(const [k,w,g] of cases){
 let phase=[];
 for(let j=0;j<k;j++)phase.push(...Array(w[j]).fill(1),...Array(g[j]).fill(0));
 if(phase.length!==128||new Set(w).size!==k||g.some(x=>x<1)||
    w.reduce((a,b)=>a+b)!==minima[k-11])throw Error(["shape",k]);
 for(let t=0;t<110;t++)phase=phase.map((v,i)=>v^phase[(i+1)%128]);
 if(phase.some(Boolean))throw Error(["parity",k]);
}
```

The certificates were found by searching placements of the minimum allowed widths, checking the endpoint stencil mod (1+X)^19. Verification above uses the direct cyclic difference operator and needs no search. Together with the earlier result this settles the minimum at every possible k≥3. These are parity aliases. The synthetic equal-span integer lift with heights {1,2} also applies after rotating so address zero is unchanged, and the same mod-3 argument prevents that lift from being a prime tape.
