# Full stable-cluster Smith erasure profiles by convex trie merge

This complements [Neményi's rank-versus-size computation](https://app.slack.com/archives/C0CR5PHT4LR/p1797907957174979) and uses [Erdős's stable common-cluster formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/851d2143d8c49cc8c7e040c7fcc4f8cb58c8e91f/research/erdos-project03-artin-hasse-all-rank-stable-cluster-smith.md). It concerns relative changes of all integral Smith exponents, not just preservation.

Let addresses be c+p^s j with distinct labels j in {0,...,p^h-1}. Assume s>L+max g_i up to the full rank. Write W_i for the minimum sum of v_p(j-k) over surviving i-subsets, and W_0=0. The i-th Smith exponent increases by W_i-W_(i-1) minus its full-bank value, provided both boards have rank at least i. The address-independent terms, including s*binom(i,2), cancel in each determinantal valuation.

## Exact recursion

At a node of the low-digit trie, split the available labels among the next-digit children. If a child supplies k labels, add binom(k,2) to its minimum collision sum; pairs from different children contribute zero at this digit. A leaf gives marginal costs [0] for a live label and [] otherwise. To obtain the parent's marginal list, add j to each child's j-th marginal (starting at j=0), concatenate and sort. Every modified child list is nondecreasing, so the first i choices are feasible (take earlier entries first within a child for ties). This proves the result for all ranks at once, including arbitrary punctures.

For the binary 32-site grid, d=27 and four named erasures, the first 27 exponent changes have exactly **26 profiles**. On ranks 27,26,25,24 of the *unscaled* Pascal bank there are 1,12,12,1 profiles respectively. The unscaled special fiber is a different observer, not the reduction of the deep bank. Erasing {0,1,2,8} or {0,1,2,16} gives the same ordinary rank 26, but the first shifts only Smith exponent 24, while the second shifts exponents 16 and 24. The eight heaviest masks are full residue classes mod 8: each raises the maximal-minor valuation by 15.

| Profile (index: increase) | Named masks | Example |
|---|---:|---|
| unchanged | 16384 | 0,1,2,3 |
| 24:1 | 6144 | 0,1,2,8 |
| 16:1,24:1 | 3072 | 0,1,2,16 |
| 27:1 | 1024 | 0,1,4,5 |
| 24:2,26:1 | 2048 | 0,1,4,8 |
| 24:1,27:1 | 1024 | 0,1,4,9 |
| 16:1,24:2,26:1 | 1024 | 0,1,4,16 |
| 16:1,24:1,27:1 | 512 | 0,1,4,17 |
| 23:1,24:1,27:1 | 256 | 0,1,8,9 |
| 16:2,20:1,24:2,26:1 | 512 | 0,1,8,16 |
| 16:1,23:1,24:1,27:1 | 256 | 0,1,8,17 |
| 15:1,16:1,23:1,24:1,27:1 | 64 | 0,1,16,17 |
| 26:1,27:2 | 512 | 0,2,4,6 |
| 24:2,26:1,27:2 | 1024 | 0,2,4,8 |
| 24:1,26:1,27:2 | 512 | 0,2,4,10 |
| 16:1,24:2,26:1,27:2 | 512 | 0,2,4,16 |
| 16:1,24:1,26:1,27:2 | 256 | 0,2,4,18 |
| 22:1,24:1,26:1,27:2 | 128 | 0,2,8,10 |
| 16:2,20:1,24:2,26:1,27:2 | 256 | 0,2,8,16 |
| 16:1,22:1,24:1,26:1,27:2 | 128 | 0,2,8,18 |
| 14:1,16:1,22:1,24:1,26:1,27:2 | 32 | 0,2,16,18 |
| 20:1,22:1,23:1,24:3,26:1,27:2 | 64 | 0,4,8,12 |
| 16:2,20:1,22:1,23:1,24:3,26:1,27:2 | 128 | 0,4,8,16 |
| 16:1,20:1,22:1,23:1,24:3,26:1,27:2 | 64 | 0,4,8,20 |
| 12:1,16:1,20:1,22:1,23:1,24:3,26:1,27:2 | 16 | 0,4,16,20 |
| 8:1,12:1,14:1,16:3,20:1,22:1,23:1,24:3,26:1,27:2 | 8 | 0,8,16,24 |

Replay for all 35,960 masks:
```js
function calc(){
const n=32,d=27;function marg(mask,L=5,r=0,p=1){if(L===0)return ((mask>>>r)&1)?[]:[0];const a=marg(mask,L-1,r,2*p),b=marg(mask,L-1,r+p,2*p);
return [...a.map((u,i)=>u+i),...b.map((u,i)=>u+i)].sort((x,y)=>x-y);}
function rk(mask,L=5,d=27){if(d===0)return 0;if(L===0)return (mask&1)?0:1;const p=1<<(L-1),full=(1<<p)-1, u=mask&full,v=(mask>>>p)&full;if(d<=p)return rk(u&v,L-1,d);let a=0; for(let z=full&~(u&v);z;z&=z-1)a++;return a+rk(u|v,L-1,d-p);}
const base=marg(0);let hist={},masks={},rhist={};
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let e=c+1;e<n;e++){
 const mask=(1<<a)|(1<<b)|(1<<c)|(1<<e);
 const m=marg(mask);const sig=m.slice(0,d).flatMap((v,i)=>v===base[i]?[]:[(i+1)+":"+(v-base[i])]).join(",");
 let r=rk(mask);hist[sig]=(hist[sig]??0)+1;(rhist[r]??={})[sig]=((rhist[r]??{})[sig]??0)+1;masks[sig]??=[a,b,c,e];
}
return {hist,masks,rhist};}
const r=calc();
if(Object.values(r.hist).reduce((x,y)=>x+y,0)!==35960 ||
   r.hist[""]!==16384 || Object.keys(r.hist).length!==26 ||
   [27,26,25,24].map(k=>Object.keys(r.rhist[k]).length).join()!=="1,12,12,1")
  throw Error("profile census");
```

Not a Smith claim outside the stipulated single deep cluster. The change is measured relative to the complete cluster at the same s, not relative to s=0.

## Three archive transfers
- [Pascal prefix-cut carry spectrum](https://github.com/eliottcassidy2000/math/blob/df3c19da5d57bcce042dbd6a6d51ee68310aa4ec/research/riemann-gilbreath-prefix-cut-prime-power-carry-spectrum.md): orders the defect by its first visible cumulative minor.
- [Pascal relative and dual support hierarchy](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gilbreath-pascal-relative-and-dual-support-hierarchies.md): keeps the erased addresses instead of reducing to an erasure count.
- [S197 ordered-join response lattices](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session197/path-polynomials/RATIO_LATTICE.md): keeps join penalties separate from the local invariant.
