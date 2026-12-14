# Shallow mixed Gilbreath masks have sparse deletion fibers

**Proved, ordered real pools.** This strengthens the [sharp one-spare obstruction](https://github.com/eliottcassidy2000/math/blob/d1c327d718a24b64a79285d2486c034f374dbcf1/research/gilbreath_one_spare_sharp_all_subset_winner_masks_20261214.md) in the row-constant case. See the [prime-tag atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/de9441f62c583fd4f304dbbf69797b0beddbfaf5/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) and [Shannon's endpoint capacity theorem](https://github.com/eliottcassidy2000/math/blob/f47027120d176786dfa2069c4f866884911370bc/05-knowledge/results/shannon_gilbreath_sharp_one_spare_three_decks_20261214.md). The proof uses the labels and order of cards, not just a deletion-deck count; compare the archive's [doily arrow sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doily-three-deletion-cyclic-vs-unmarked-payoff.md).

Number the adjacent-gap row zero, and the first winner row one. Fix a size-m mask whose first k−1 rows are all strictly right and whose row k contains **no** right wins, where 2≤k≤m−2. On any pool p[0]<…<p[m], at most k+2 cards (one omitted input each) realize the mask. The mirror holds with right and left swapped. Therefore on a pool of any P≥m+1 inputs the fraction of m-subsets realizing this mask is at most **(k+2)/(m+1)**, without any assumption about which endpoint cards agree. This complements the [adjacent-mark seam bound](https://github.com/eliottcassidy2000/math/commit/0a3ba5b51f9f7704b3464594b5ab54e15980531c): here an entire row may be constant, so there is no within-row seam.

**Three-card witness.** Let g[i]=p[i+1]−p[i]. Three realizing deletions a<j<b with j≥k+1 and a≤j−2 are impossible. Consider the row-k cone with last input p[j] in the card deleting b, on the k+2 inputs starting at p[j−k−1]. The card deleting j replaces just its last input by p[j+1]. The first k−1 comparisons along its right edge are right wins in both cards. The increment g[j] therefore propagates unchanged through all of them, and the left parent is unchanged. In the b-card, the first row certifies increasing gaps up through g[j−1]. The untouched left parent is at most g[j−1] since unsigned differences never exceed their larger parent. In the a-card both g[j−1] and g[j] are unmerged adjacent gaps, so its first row gives g[j]>g[j−1]. The j-card right parent is at least g[j], already larger than its left parent. This contradicts the prescribed row k. The three cards are used differently: b provides the old flank, j replaces the endpoint, a prices the increment.

If there were k+3 realizing deletions, take their minimum a, second largest j and largest b. Then j≥k+1 and j−a≥k+1≥2. This gives the local bound. Double count pairs of a realizing m-subset inside an (m+1)-subset: each realizing subset appears P−m times, while every (m+1)-subset contributes at most k+2. This proves the stated fraction.

**Endpoint corollary.** If the first and last m-input windows share this mask, then every j in [k+1,m−1] fails, by taking a=0,b=m. So even when many intermediate deletions are not available, any available one from that interval detects a defect by row k. For a left-leading mask reflect the deletion interval. If the first row on the two endpoint cards consists of ties, all source gaps are equal, and deleting any interior point puts a double gap beside a single gap, so it fails immediately. The interval statement cannot simply be extended to the whole interior: gaps (1,10,17,22) give the same (R,R;L) mask on cards 0,1,4.

This is a uniform-deck upper bound, not a prime-selection guarantee. The missing step is showing that the actual allowed or realized selection language supplies the particular cards that expose a defect.

## Exact finite replay

```js
function mask(g){let a=[];while(g.length>1){let d=g.slice(1).map((v,i)=>v-g[i]);a.push(d.map(Math.sign));g=d.map(Math.abs);}return a;}
let pools=0,tests=0,endpoint=0;
for(let m=3;m<=7;m++) {
 function visit(g){
  if(g.length<m){for(let x=1;x<=5;x++)visit([...g,x]);return;}
  pools++;
  let masks=Array.from({length:m+1},(_,j)=>mask(j===0?g.slice(1):j===m?g.slice(0,-1):[...g.slice(0,j-1), g[j-1]+g[j],...g.slice(j+1)]));
  let keys=masks.map(JSON.stringify);
  for(let i=0;i<keys.length;i++){
   if(keys.indexOf(keys[i])!==i)continue;
   let s=masks[i][0][0];if(!s||masks[i][0].some(x=>x!==s))continue;
   let k=masks[i].findIndex(row=>row.some(x=>x!==s))+1;
   if(k<2||masks[i][k-1].some(x=>x===s))continue;
   tests++;
   let f=keys.reduce((a,x,j)=>x===keys[i]?[...a,j]:a,[]);
   if(f.length>k+2)throw Error(JSON.stringify({g,f,k}));
   if(f[0]===0&&f.at(-1)===m){
    endpoint++;
    if(f.some(j=>j>0&&j<m&&(s>0?j>=k+1:j<=m-k-1)))throw Error(JSON.stringify({g,f,k}));
   }
  }
 }
 visit([]);
}
console.log({pools,tests,endpoint});
```

Observed: `{"pools":97625,"tests":572,"endpoint":6}`.
