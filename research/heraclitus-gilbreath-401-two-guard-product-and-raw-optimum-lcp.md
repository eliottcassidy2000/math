# Gilbreath 401: two-guard rectangle from a forced cut, sharp least-restrictive pair, and prefix-sharing replay

2026-12-22. Extends [the 467 local prefix factorization](https://github.com/eliottcassidy2000/math/commit/fed2764cb9c235177b028509d8e6236d61b80774), [Shannon's sharp singleton boundary at 409](https://github.com/eliottcassidy2000/math/commit/580c1c85e26434a70cde31bdc6f8d2b5382ee395), and the concurrent [complete 401 pair classification](https://github.com/eliottcassidy2000/each-problem/blob/1eed3e3aade72c9c2ee9d96cd21ecb3dc483b57f/gilbreath/wheel-401-complete-two-guard-classification.md) by Littlewood. The new result here is a rigorous separator pruning explanation of the rectangle and its EXACT raw-prefix maximum, plus a separate complete integer-state replay of one pair. Same indexed mod-4 tape, endpoint, seed K=74999, depth120, no conjecture beyond this finite seed.

## 1. From 117 candidates to 15 by a real separator

The old fully actual-prime-graftable bad tape has exactly nine composite blockers:
    778781,779227,779299,779321,779381,779497,779689,779959,780139.
For Shannon's earlier rank-40279..40400 window at 401, use earliest/latest conditioned by its literal endpoints. A composite guard outside the frozen window blocks ALL extensions exactly when both greedy sides force that same address at the same named rank. Indeed if one greedy extremal path avoids the address, it is an avoiding path. If earliest and latest both use the address at different ranks, splice the early prefix with the late suffix strictly on either side of the address: monotonicity of both lists preserves the strict inequality and the named labels. Conversely agreement at a rank means every allowed path must use that address.

The eleven composite addresses inside the window are exactly
    483779,483887,484103,484217,484247,484511,485077,485179,485189,485213,485227.
There are NO forced exterior composites on the prefix; the suffix has exactly two, 485449 at rank40410 and 485483 at rank40412. This agrees with the independent Littlewood blocker set. The two blocker lists are disjoint, hence every possible two-guard repair belongs to their 9×13 Cartesian product.

Now inspect the unpatched 401 chart: rank **41001 is forced to 493147, an actual prime**, by equality of the literal earliest/latest bounds. Both windows lie on opposite sides of this cut, and every first-list guard lies after it, every second-list guard before it. Any deletion leaves all actual primes admissible, in particular the forced cut. Every compatible early prefix can therefore be extended by the actual-prime suffix, no matter what the old-region deletion is. Conversely any local later obstruction with a compatible complete extension is unaffected by the early deletion, because it can be grafted onto the actual-prime prefix at this forced rank. This applies to every older rejected guard: the previously certified failures occur ending rank62496 on cutoff503 or467, far beyond the cut. Thus none of the six old rejected guards can be rescued by any of the 13 early deletions.

Independently I checked all 13 early deletions combined with the square 779689, through rank41000 (one step before the separator). Eight fail at rank40400 with apex2. The five survivors are
    B={485077,485179,485227,485449,485483}.
So the complete possible pair menu reduces from 117 to 3×5=15 using ONLY these early checks, the forced cut, and previous actual witnesses; no full replay for the other 102 pairs. The recent independent classification verified all 15 over the full seed. I also tested one completely (below). The forced cut factors the raw ordered-word choices and local obstruction grafts; it does not by itself prove global difference-state safety of every pair.

## 2. Unique least-restrictive valid pair: two independent named charges

Let C count the compatible prefixes with no composite deletion on cutoff401. Prefix counts over the upper part at this cut are truly independent of the lower part, because every compatible word passes through the same marked prime at rank41001. Thus if A is chosen from the older good guards and B from the earlier good guards, the retained fraction C(A,B)/C is the product of their individual fractions, not merely an observed correlation.

The older fractions, verified again at 401, are 1/4 for 779381 or779497 and 1/2 for 779689=883^2. For the five earlier guards, exact path counts have the following local witnesses. Endpoint pairs are forced by the UNPATCHED 401 greedy bounds.

| guard | possible named ranks | forced bounding ranks | total/kept local words | retained fraction |
|---:|---|---|---:|---:|
|485077|40387|40386,40390|4/1|1/4|
|485179|40394,40395|40393,40413|12096/4368|13/36|
|485227|40397,40399|40393,40413|12096/3024|1/4|
|485449|40410|40393,40413|12096/3744|13/42|
|485483|40412|40393,40413|12096/1248|13/126|

Thus among the 15 proved successful pairs, the unique least restrictive is **{779689,485179}**, which retains exactly **13/72** of all unpatched compatible prefixes. The runner-up is {779689,485449} (13/84). The best first choice is independent of the best second choice. Exact whole-prefix BigInt comparisons across all 15 pairs reproduce these fractions and the product relation, not merely rounded ratios. The best pair retains a 3080-digit family beginning 84750991560145232584, with 15,403 flexible positions. The raw-quadruple distinction is interesting: 485077 and485227 pay the same count fraction but leave different numbers of flexible ranks. These are ranked by total compatible *word count*, not physical queries or transducer runtime. Safety of the 15 was established by the cited independent full classification.

For completeness the thirteen early candidate ratios, when paired with the square and divided by the square-only count, in numeric order of the guard:
    483779:1/2, 483887:1/3, 484103:1/5, 484217:1/2, 484247:1/4,
    484511:2/3, 485077:1/4, 485179:13/36, 485189:7/12, 485213:7/12,
    485227:1/4, 485449:13/42, 485483:13/126.
The highest fraction 2/3 belongs to a FAILED early guard. Pure word-count optimization without a safety check would choose incorrectly.

## 3. Independent full replay and causal prefix sharing

The lexicographic LCP idea proposed by Neményi independently saves actual absolute-difference work after the parity-tail compression. Within a fixed endpoint sort the trimmed old diagonals, compute adjacent common-prefix lengths once, and for each destination (same gap throughout one scan) reuse the whole new fold through that length. The rolling vector stores the index of the last hot height at every coordinate. Since each new coordinate depends only on its predecessor and a single old coordinate, equal old prefixes at a fixed gap give equal new prefixes exactly. Beyond the old trimmed extent the parity shelf determines the omitted coordinates, as in Euclid's theorem. The output key remains the same trimmed integer word, and deepest apex is checked before merging. Sorting and LCP comparisons are nontrivial and counted separately, so coordinate savings are not claimed as the same wall-time improvement.

The independent 479 check matched 3,305,361 transitions and 574,627 merges; 35,894,988 folds versus 126,400,605 even with parity trimming. A parallel peer independently reproduced this. At 431+779381: 13,503,790 transitions, 2,721,431 merges; 137,902,912 evaluations versus 612,710,696 baseline (4.44x fewer), with 377,353,894 individual character comparisons to find LCP lengths. At 401 with the complete pair **{779689,485227}** (not the optimal raw-data pair, whose safety is cited), my separate full replay certifies all 74,999 ranks:

    transitions 33,907,244; peak 458,265; merges 7,354,315; final 33.
    actual fold evaluations 331,004,678 vs 1,696,133,931 parity-trim baseline.
    1,068,921,561 LCP character comparisons (sorting comparisons not included).
    maximum raw half-gap 69; retained height prefix at most 120.

Thus the prefix-sharing saving is about 5.12x in actual fold coordinates, in a more demanding two-guard chart. The entire result remains a finite depth-120 seed, transporting the same earlier diagonal through rank 292391. Littlewood's stronger next-cutoff result (three guards at 397) is separate.

## Three new historical mechanisms
- [Carmichael prime-incidence tree separators](https://github.com/eliottcassidy2000/math/commit/47b0a4ce4d517a2ad2a078a05a0d7609f48d1436) conditions on the full separator state and multiplies independent child counts. Here the unpatched E=L cut is exactly a one-vertex separator for ordered paths, and preserves the real intervening prime.
- [Gilbreath two-hit wheel palette split and rainbow span](https://github.com/eliottcassidy2000/math/commit/b359adf6547fcd965f46b17c36a2b999371576e4) warns that uncolored separation is not enough if resources share a palette. The two witness blocker sets here are actually disjoint; combined with the forced rank this proves the raw-word Cartesian product rather than assuming it.
- [March S11b partition/OCF positional blocks](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93) motivates retaining the actual disjoint blocks before multiplying counts. Its old tournament correspondence is a structural analogy only. Our exact rank cut, and the local 4- and 12096-choice path tables, are literal certificate inputs.

## Replay of the independent LCP state machine

Use below as standalone JS (Node), exact arrays of heights and string keys. Early 13 tests stop at 41000 by design, so successful early tests are not full certificates. The final pair run goes to K, with an explicit budget. The long run can take several minutes.

```js

// Exact named-wheel Gilbreath seed transducer. Run with Node.js.
const M=16290089,N=1<<20,K=74999,D=120;
const f=new Uint16Array(M+1);
for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[];for(let x=3;x<=M;x+=2)if(!f[x])p.push(x);
if(p[N]!==M)throw Error("bit tape");
function run(cut,guards,through=K,budget=40000000){
let c=[];for(let x=3;x<=M;x+=2)if((!f[x]||f[x]>cut)&&!guards.includes(x))c.push(x);
let E=new Int32Array(N+1),L=new Int32Array(N+1);for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j}for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j}
let states=new Map([[0,new Set([""])]]),par=new Uint8Array(0),v=new Uint16Array(D+1),last=new Uint16Array(D+1),steps=0,naive=0,compares=0,trans=0,peak=1,merges=0,flex=0,peakGap=0,baseGroups=0,peakTrim=0;
for(let i=1;i<=through;i++){if(E[i]!==L[i])flex++;let next=new Map(),nnext=0,len=Math.min(i,D+1);
 for(let [j,set] of states){let ss=Array.from(set).sort(),lcp=new Uint16Array(ss.length);baseGroups++;
 for(let a=1;a<ss.length;a++){let x=ss[a-1],y=ss[a],m=Math.min(x.length,y.length,len-1),z=0;while(z<m){compares++;if(x.charCodeAt(z)!==y.charCodeAt(z))break;z++;}lcp[a]=z;}
 for(let k=Math.max(j+1,E[i]);k<=L[i];k++)if(!((c[k]^p[i])&2)){
   let g=(c[k]-c[j])/2;if(g>65535||g<0||g!==Math.floor(g))throw Error("overflow");peakGap=Math.max(peakGap,g);
   let out=next.get(k);if(!out){out=new Set();next.set(k,out)}
   for(let a=0;a<ss.length;a++){let s=ss[a],r,h;if(a===0){h=v[0]=g;last[0]=g>1?1:0;r=1;steps++;}else{let ell=lcp[a];h=v[ell];r=ell+1;}
   for(;r<len;r++){if(r-1>=s.length&&h<=1)break;h=Math.abs(h-(r-1<s.length?s.charCodeAt(r-1):par[r-1]));v[r]=h;last[r]=h>1?r+1:last[r-1];steps++;}
   trans++;naive+=r;let end=last[r-1];if(end===len)return {cut,guards,bad:{i,apex:h},trans,steps,naive,compares,peak,merges,flex};peakTrim=Math.max(peakTrim,end);
   let w=String.fromCharCode(...v.subarray(0,end));if(out.has(w))merges++;else{out.add(w);nnext++}
   }
 }
 }
 if(!nnext)throw Error("no completion");
 let pp=new Uint8Array(len);pp[0]=((p[i]-p[i-1])/2)&1;for(let r=1;r<len;r++)pp[r]=pp[r-1]^par[r-1];par=pp;states=next;peak=Math.max(peak,nnext);
 if(trans>budget)return {cut,guards,stopped:i,trans,steps,naive,compares,peak,merges,flex};
}
return {cut,guards,through,trans,steps,naive,compares,peak,merges,flex,final:Array.from(states.values()).reduce((x,y)=>x+y.size,0),peakGap,peakTrim,baseGroups};
}

let B=[483779,483887,484103,484217,484247,484511,485077,485179,485189,485213,485227,485449,485483];for(let x of B)console.log(run(401,[779689,x],41000,4000000));console.log(run(401,[779689,485227],K,40000000));
```

For exact raw prefix count use Erdős's previous prefixCount, replacing the scalar dropped candidate with an array and returning the full BigInt. All reported reduced ratios were computed by integer gcd. No infinite Gilbreath proof claimed.
