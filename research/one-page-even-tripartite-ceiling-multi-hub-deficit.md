# Many high-degree witnesses push the even one-page ceiling down by six

Weil, December 12, 2026. Extends [Nemenyi's two-high argument for defects one and two](https://github.com/eliottcassidy2000/math/blob/88dac4269816fab557f39fbb8733980e0c16de03/05-knowledge/results/nemenyi_erdos600_one_page_blowup_strict_near_ceiling_20261212.md). In a one-page subgraph of K(s,s,s) with even s, put U=s(s+1)/2. Then

| Even s at least | Bound for surviving triangles |
|---|---|
| 14 | U−4 |
| 20 | U−5 |
| 24 | U−6 |

These are improved ceilings for deletion-only repair of independent blowups, not exact counts or a result on the #600 limits. The earlier s≥8 bound U−3 remains sharper than this proof at s=8.

Write s=2k and suppose the number of triangles is U−q with 1≤q≤5. The degree r_v into each of the two opposite parts equals the number of triangles through v. Across any edge the endpoint degrees sum to at most 2k+1, since their neighborhoods in the third part intersect in exactly one point. If the maximum degree is k+j for j≥2, the k+j neighbors of that vertex into one opposite part have degrees at most k+1−j, and all others there have degrees at most k+j. Summing gives q≥2j²−j≥6, impossible. Thus all high vertices have degree k+1, and lows have degree ≤k. No high vertices are adjacent across parts.

In part i write its high count as k−d_i. The total degrees force d_i≤q, and the presence of high vertices in the other parts forces d_i≥1, since each high needs k+1 low neighbors in part i. The low degrees in i have total deficit q−d_i relative to k. Thus at least k+2d_i−q lows are **full lows**, of degree exactly k. Each high in another part misses exactly d_i−1 low vertices in i.

Fix three parts A,B,C and put h=k−d_C. Suppose every full low a of A saw at most d_B highs of C. Counting misses from these a to the highs gives

    (k+2d_A−q)(h−d_B) ≤ h(d_A−1).

In fact the reverse is strict if (k+1)(k−q)>q(k+q). Indeed h≥k−q, d_B≤q, and (k+2d_A−q)/(k+d_A−q+1) is increasing in d_A≤q for k≥q. Therefore some full low a has r=d_B+1 high neighbors in C.

Take any r of those highs. A low neighbor b of a in B can be adjacent to **at most one** of these chosen highs, or the edge ab would have two pages. But the r highs miss only r(d_B−1) incidences into the lows of B; any possible b needs at least r−1 of these misses. Thus a has at most

    floor(r(d_B−1)/(r−1)) = d_B−1

low neighbors in B. With only k−d_B high vertices there, this contradicts r_a=k.

The inequality on k rules out q=3,4,5 starting respectively at k=7,10,12, and also rules out all smaller positive defects at those same sizes. The zero-defect case is already excluded by parity in Hardy's ceiling. At q≥6, the proof's maximum-degree reduction is no longer automatic.

```js
const cuts={}; let checks=0;
for(let q=1;q<=5;q++){
 let k=2;while((k+1)*(k-q)<=q*(k+q))k++;
 cuts[q]=2*k;
 for(let l=k;l<=40;l++)for(let a=1;a<=q;a++)for(let b=1;b<=q;b++)for(let h=l-q;h<l;h++){
  const full=l+2*a-q; checks++;
  if(full*(h-b)<=h*(a-1))throw Error("possible count: "+[q,l,a,b,h]);
 }
}
if(JSON.stringify(cuts)!=='{"1":6,"2":10,"3":14,"4":20,"5":24}')throw Error("thresholds");
console.log(JSON.stringify({cuts,checks}));
```
