# An optimal wheel certifies the seed against up to two primitive excursions

On the first 262,144 prime half-gaps, with endpoints, band-and-parity input, and baseline tests at 3 and 5, the exact row-110 certificate holds for **every completion with at most two primitive excursions** using seven further test primes:
`13, 43, 47, 67, 761, 1223, 1409`.

A primitive excursion is an interval of nonzero cumulative displacement with zero displacement on either side; it may contain any number of edited raw gaps. This broadens the [optimal finite two-edit wheel](https://github.com/eliottcassidy2000/math/blob/1e8e79f2dac05d8600a6d32644f87fce435806a0/research/lagrange-gilbreath-global-two-edit-wheel-beyond-radius-twelve.md): the optimization is unchanged, but sufficiency now covers all edit counts within **two excursions**, including up to 32 edits as a loose ceiling from the separate 16-edit maximum. It is not protection against three or more distinct excursions.

**Why it works.** The [two-excursion replay](https://github.com/eliottcassidy2000/math/blob/168811014cc209b72f827044d47fa13d443d8bef/research/heraclitus-gilbreath-row110-two-clean-primitive-excursions-compose.md) verifies that any two individually clean excursions compose, including every pair that can interact in the difference triangle. Among the 58,537 individual baseline-wheel excursions, the only bad ones are the 13 below. Closing an excursion resets the shifted prime positions; each extra prime rejects the excursion just when it divides at least one shifted mark there (with equality allowed). Consequently every allowed constituent is clean after the panel is applied. A failing constituent by itself is also a valid rival, so every sufficient panel must hit its list.

| Raw edited indices | Complete rejection list |
|---|---|
| 141716, 141717 | 17, 43, 2593 |
| 141718, 141719 | 19, 67, 1489 |
| 141718, 141720 | 19, 67, 151, 1489, 12553 |
| 141718, 141721 | 7, 11, 19, 67, 103, 151, 239, 1489, 12553 |
| 149677, 149679 | 17, 101, 1171, 1409, 1427 |
| 149678, 149680 | 71, 1409, 1427, 28319 |
| 149680, 149681 | 13, 154667 |
| 149683, 149684 | 47, 179, 239 |
| 149685, 149687 | 67, 317, 6343, 30011 |
| 202315, 202317 | 761, 1237, 2251, 3659 |
| 224658, 224659 | 1223, 2549 |
| 224661, 224662 | 7, 43, 10357 |
| 224670, 224672 | 47, 83, 113, 587, 37561 |

The seven lists beginning at indices 141716, 141718 (ending 141719), 149678, 149680, 149683, 202315 and 224658 are pairwise disjoint. They prove the seven-test lower bound even with unrestricted test primes. Exhaustive search over the complete lists gives exactly 32 size-seven panels, and the smallest largest test prime is 1409. The indicated panel attains both bounds. Trial division of the shifted marks supplies the lists; the prime prefix is the same as in the pinned replay.

```js
const rows=[[17,43,2593],[19,67,1489],[19,67,151,1489,12553],[7,11,19,67,103,151,239,1489,12553],[17,101,1171,1409,1427],[71,1409,1427,28319],[13,154667],[47,179,239],[67,317,6343,30011],[761,1237,2251,3659],[1223,2549],[7,43,10357],[47,83,113,587,37561]];
let best=Infinity,least=Infinity,answer=null;
const panels=new Set();
function dfs(U,S){
 if(!U.length){
  if(S.length<best){best=S.length;least=Infinity;panels.clear();}
  const v=S.slice().sort((a,b)=>a-b),key=v.join();
  if(!panels.has(key)){panels.add(key);if(v.at(-1)<least){least=v.at(-1);answer=v;}}
  return;
 }
 if(S.length>=best)return;
 const r=U.reduce((a,b)=>a.length<=b.length?a:b);
 for(const p of r)dfs(U.filter(x=>!x.includes(p)),[...S,p]);
}
dfs(rows,[]);
if(best!==7||least!==1409||panels.size!==32||answer.join()!=="13,43,47,67,761,1223,1409")throw Error("wheel optimum");
```

This is a finite wheel certificate, not a claim of indefinite seed renewal.
