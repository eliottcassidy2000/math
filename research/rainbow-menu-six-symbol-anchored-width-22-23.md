# Six-symbol anchored rainbow width is 22 or 23

An anchored bank has q named positions A rainbow in every coordinate, and q−1 other positions B. It must cover all q-subsets of A∪B by rainbow coordinates. The [earlier shell argument](https://github.com/eliottcassidy2000/math/blob/2a8018e18c1f6037294d81ac1bff94d0de5d9805/research/cauchy-rainbow-menu-anchored-widths-three-four-five.md) bounded six symbols below by 20. Keeping individual symbols within each swap shell improves this to 22, even allowing unbalanced coordinates. The 23-permutation witness below establishes the upper bound.

## Refine the shell by a named symbol

Rename symbols in each coordinate by the position of their occurrence on A. For a fixed symbol v, let x_i be the number of coordinates labeling B-position i by v. If D is a k-subset of B, the removed k-subset of A can be any of the C(q,k) choices. Exactly b=C(q−1,k−1) of those choices contain v. They require distinct coordinates, each with at least one occurrence of v in D. Consequently every k of the x_i sum to at least b. This uses only that A is rainbow; repeated symbols on B are allowed. Order the x_i increasingly. The kth smallest is at least ceil(b/k), and the sum of the first k is at least b. Every symbol therefore has total multiplicity at least b+(q−1−k)ceil(b/k). Summing over the q symbols:
```
anchored width >= ceil(q [b + (q−1−k) ceil(b/k)]/(q−1)).
```
For q=6,k=3 this is ceil(6·18/5)=22. It also gives an analytic proof of the seven-coordinate lower bound for four symbols (take k=2), and improves the simple middle-shell bounds from 70 to 71 at q=8 and from 252 to 256 at q=10.

## Certified 23-coordinate cover

Each row lists a permutation of 0,…,5. On A use the labels 0,…,5 in that order. On B use the *first five* entries of the row; the sixth is the unused symbol (equivalently, an auxiliary marker). The replay checks all 462 q-subsets directly, without requiring the search that found the rows.

```js
const rows=["152304","321405","502134","543102","203541","214503","321540","145023","542013","024513","013245","210435","041352","253410","132045","305142","531420","423051","430152","504321","134250","305214","015324"];
let n=0;
for(let s=0;s<2048;s++)if(s.toString(2).split('1').length===7){
 n++;
 if(!rows.some(p=>new Set(Array.from({length:11},(_,j)=>j<6?j:Number(p[j-6])).filter((_,j)=>s>>j&1)).size===6))throw Error('missed '+s);
}
if(n!==462||rows.length!==23||rows.some(p=>new Set(p).size!==6))throw Error('size');
```

This leaves the anchored 22-coordinate case open. It is not a lower bound for unanchored six-symbol banks and is not a realization by prime phases.
