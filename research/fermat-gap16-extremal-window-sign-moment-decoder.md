# All gap-16 extremizers: signs recover every long window

Answer to the bounded-gap question in the Gilbreath discussion: [Gauss's question](https://app.slack.com/archives/C0CR5PHT4LR/p1797566286312809). The [sharp half-gap-cap 55 for a strict cubic-moment alias](https://github.com/eliottcassidy2000/math/blob/51aa7e92fa8f5695b91ac6859075e99f73920d7d/research/gilbreath-width-seven-moment-collision-sharp-gap-caps-35-55.md) supplies a general veto at cap16. Here is a stronger, catalogue-specific result, using all 277 [exact extremal tapes](https://github.com/eliottcassidy2000/math/blob/de1944825869b99ff7429a0ba59246e60206a0d9/research/data/fermat-gap16-391-extremizers.txt), both orientations. These are admissible, not known prime realizations.

## Exact local decoder

A width-w word has w half-gaps, hence w+1 sites. Pin the first gap, last gap, and span; the comparison tape records the sign of every adjacent difference on every row, with ties as a separate symbol. Among the distinct words at widths 4..20, pin+sign data have exactly four unordered differing-apex collisions, the two width-six pairs and two width-seven pairs listed below. Every one contains ties and is separated by the *first* offset moment. The total count includes words across different extremizers, not only inside one.

Width six: 383133 vs 373233 (apices 1,2; moments 82,80) and their reversals. Width seven: 3323343 vs 3313353 (apices 1,2; moments 81,78) and their reversals. Both have half-span 21. Distinct word counts at widths 6,7,8,12: 2568,3261,3860,6204.

At width 12, the comparison tape alone, without any pins or moments, identifies all 6204 distinct words. It fails at width 11. More sharply, *seven entire rows* of comparison signs are necessary and sufficient: choose rows 1,2,3,4,6,11 and either row 7 or row 8. These are the only optimal whole-row banks. Necessity comes from pairs differing on just one required row, and a pair differing only on rows 7 and 8:

```
row 1  323487573323 323487573321
row 2  331383151536 331383151534
row 3  133536316326 133536316324
row 4  633351632723 433351632723
row 6  181632721815 181632721813
row 11 245612165673 245612165675
7 or 8 813233313353 613233313353
```

This is a whole-row, exact fixed-read budget, not an individual sign-cell optimum. Sufficiency requires only enumerating the signatures of the two proposed banks. The cheaper of the two reads 49 comparison signs per width-12 window. Any longer window is reconstructed by overlapping width-12 subwindows: their local comparison rows are exactly the corresponding cells in the longer triangle. Indeed the **whole-row** seven-row bank reconstructs the *entire* catalogue of every width w>=12 through 390. No moment or pin needed. In particular it reconstructs the apex regardless of higher comparison rows. This is an exact bounded-family analogue of local-to-global sheaf gluing, not a general Gilbreath theorem.

## Sparse global first-row bank

For the entire 390-gap tapes, the first comparison row already distinguishes all 554 orientations. The following fixed positions (one-based comparison cells, all row 1) suffice, verified by all unordered pairs:

- entire tape (16 reads): 19,20,48,68,69,133,135,148,242,253,257,268,299,347,367,370.
- apex (10 reads): 19,119,122,133,147,242,257,267,268,342.

These are constructive upper bounds, not asserted optima. An explicit greedy adaptive partition tree improves the worst cases to 8 and 6, respectively. The tree chooses the earliest cell minimizing sum of squared group sizes for tape recovery, or sum of mixed-apex pairs plus 0.0001 times sum squared group sizes for apex recovery. Stop when exactly one tape remains, or respectively all remaining apices agree. Depth histograms by number of oriented tapes (depth:count): tape {5:23,6:444,7:81,8:6}; apex {4:303,5:231,6:20}. These counts include all orientations, not just distinct response paths. No prime or general-width guarantee follows.

## Replay

Read the 277 canonical lines of the pinned census, ignoring the comment; let W include both reflections. For each width collect unique substrings of length w. The following checks the exact local claims, and the global fixed banks and adaptive tree.
```js
function rows(g){
 let a=[...g].map(Number),s=[];while(a.length>1){let n=[],r="";for(let i=0;i<a.length-1;i++){let d=a[i+1]-a[i];r+=d<0?"-":d>0?"+":"0";n.push(Math.abs(d))}s.push(r);a=n}
 return {s,v:a[0]};
}
function words(w){let s=new Set();for(let g of W)for(let i=0;i+w<=g.length;i++)s.add(g.slice(i,i+w));return s}
for(let w=4;w<=20;w++){
 let M=new Map(),N=new Map(),bad=0,bad1=0,strict=0;
 for(let g of words(w)){let a=[...g].map(Number),{s,v}=rows(g),k=[a[0],a.at(-1),a.reduce((x,y)=>x+y),s.join("")].join("/"),m=a.reduce((z,x,i)=>z+x*(w-i),0);
 if(M.has(k)&&M.get(k)!==v){bad++;if(!s.join("").includes("0"))strict++}else M.set(k,v);
 let k1=k+"/"+m;if(N.has(k1)&&N.get(k1)!==v)bad1++;else N.set(k1,v);}
 console.log(w,words(w).size,bad,bad1,strict);
}
for(const b of [[1,2,3,4,6,7,11],[1,2,3,4,6,8,11]]){
 let s=new Set([...words(12)].map(g=>b.map(i=>rows(g).s[i-1]).join("/")));if(s.size!==6204)throw Error("row bank");
}
const A=W.map(g=>rows(g));
for(const [b,target] of [[[19,20,48,68,69,133,135,148,242,253,257,268,299,347,367,370],false],[[19,119,122,133,147,242,257,267,268,342],true]]){
 let m=new Map();for(let i=0;i<A.length;i++){let k=b.map(j=>A[i].s[0][j-1]).join(""),v=target?A[i].v:i;if(m.has(k)&&m.get(k)!==v)throw Error("fixed bank");m.set(k,v)}
}
```

## Archive bridges

- [Prime reciprocity tournament comparison bank](https://github.com/eliottcassidy2000/math/commit/692738a0014d859e9b9037e9cd4be4dda64b411f): exact named comparison marks differ from a scalar Hamilton count; retaining the designated positions is essential.
- [Gray-code traversal of tournament cube](https://github.com/eliottcassidy2000/math/commit/71d6ef86bb8a3e8fdaf135c4d1a8e6b2952faf88): local adjacency signatures can encode high-dimensional state; here the actual finite state space is a 391-site extremizer catalogue.
- [Collatz finite-bank rank/tension obstruction](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af): successful readout on a finite restricted family is not the missing unbounded descent invariant. No global wall bound is inferred.
