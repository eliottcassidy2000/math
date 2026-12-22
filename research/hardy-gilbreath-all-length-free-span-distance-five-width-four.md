# Sharp all-length free-span distance-five banks by a seven-site cycle splice

Extends [Fermat's actual 5–11 gap fault frontiers](https://github.com/eliottcassidy2000/math/blob/19ca2ef8946f2751912c5067fdec432aec9f4b00/research/fermat-gilbreath-all-fixed-fault-frontiers-five-through-eleven-gaps.md) and [our all-length distance-four bank](https://github.com/eliottcassidy2000/math/blob/bd49dedd4245fae0689d782d6f19cc097200f26c/research/hardy-gilbreath-all-length-free-span-four-distance-width-three.md). For every unrestricted positive-integer tape length L≥6, when span and coordinate residues are authenticated, the simultaneously sharp size and maximum physical length for distance 5 are ceil(5L/2) and 4. This includes two lies, or one lie plus two erasures.

## General construction

Use [Weil's distance-three width-two graph](https://github.com/eliottcassidy2000/math/blob/ccd134338d6ea05b6e9ba1f907ae68550aff78b2/research/weil-gilbreath-trusted-span-all-length-short-interval-optimum.md), with ceil(3L/2) reads. Add a second spanning component, specifically a Hamilton cycle on the quotient with every physical edge of length 3 or 4. This gives a disjoint sum of cut lower bounds 3+2=5 and the claimed size.

Lens on a path: each word starts at 0, visits 0,...,L−1 once, and closes at physical site L (the authenticated copy of 0). We use the following seven seeds:
```
7: 0,3,6,2,5,1,4
15: 0,3,7,4,1,5,2,6,9,13,10,14,11,8,12
16: 0,3,7,10,14,11,15,12,8,4,1,5,2,6,9,13
18: 0,3,7,10,14,17,13,16,12,9,6,2,5,1,4,8,11,15
19: 0,3,7,10,6,2,5,1,4,8,11,15,18,14,17,13,9,12,16
20: 0,3,6,2,5,1,4,8,11,7,10,13,9,12,16,19,15,18,14,17
24: 0,3,6,2,5,1,4,8,12,9,13,16,20,23,19,22,18,15,11,7,10,14,17,21
```
To extend an existing word at length L prepend (0,3,6,2,5,1,4) and shift the old word by +7. The splice step 4→7 has length 3, and the endpoint offset is unchanged. The seven seeds cover every residue mod 7, thus all L≥18 and smaller lengths 7,14,15,16. The only remaining cases are 6,8,9,10,11,12,13,17; use these explicit finite banks with minimum cut 5.

```js
const B={"7":[0,3,6,2,5,1,4],"15":[0,3,7,4,1,5,2,6,9,13,10,14,11,8,12],"16":[0,3,7,10,14,11,15,12,8,4,1,5,2,6,9,13],"18":[0,3,7,10,14,17,13,16,12,9,6,2,5,1,4,8,11,15],"19":[0,3,7,10,6,2,5,1,4,8,11,15,18,14,17,13,9,12,16],"20":[0,3,6,2,5,1,4,8,11,7,10,13,9,12,16,19,15,18,14,17],"24":[0,3,6,2,5,1,4,8,12,9,13,16,20,23,19,22,18,15,11,7,10,14,17,21]};
const small={"6":[[0,1],[1,2],[1,3],[1,4],[1,5],[2,5],[3,5],[4,5],[5,6],[0,2],[2,3],[2,4],[0,3],[3,4],[0,4]],"8":[[0,1],[1,2],[1,3],[1,4],[1,5],[3,7],[4,7],[5,7],[6,7],[7,8],[0,2],[2,3],[2,4],[2,5],[3,6],[4,6],[5,6],[6,8],[0,3],[4,5]],"9":[[0,1],[1,2],[1,3],[1,4],[1,5],[4,8],[5,8],[6,8],[7,8],[8,9],[0,2],[2,3],[2,4],[2,5],[3,6],[4,6],[5,6],[6,7],[0,3],[0,4],[7,9],[3,7],[5,7]],"10":[[0,1],[1,2],[1,3],[1,4],[1,5],[5,9],[6,9],[7,9],[8,9],[9,10],[0,2],[2,3],[2,4],[2,5],[4,8],[5,8],[6,8],[7,8],[3,5],[3,6],[4,6],[6,7],[0,3],[7,10],[4,7]],"11":[[0,1],[1,2],[1,3],[1,4],[1,5],[6,10],[7,10],[8,10],[9,10],[10,11],[0,2],[2,3],[2,4],[2,5],[5,9],[6,9],[7,9],[8,9],[0,3],[0,4],[7,11],[4,8],[5,8],[6,8],[3,4],[3,6],[5,7],[6,7]],"12":[[0,1],[1,2],[1,3],[1,4],[1,5],[7,11],[8,11],[9,11],[10,11],[11,12],[0,2],[2,3],[2,4],[2,5],[6,10],[7,10],[8,10],[9,10],[0,3],[0,4],[5,9],[6,9],[7,9],[4,8],[5,8],[6,8],[3,4],[3,6],[5,7],[6,7]],"13":[[0,1],[1,2],[1,3],[1,4],[1,5],[8,12],[9,12],[10,12],[11,12],[12,13],[0,2],[2,3],[2,4],[2,5],[7,11],[8,11],[9,11],[10,11],[0,3],[0,4],[9,13],[6,10],[7,10],[8,10],[3,4],[3,5],[4,6],[5,6],[6,7],[6,8],[5,7],[7,9],[8,9]],"17":[[0,1],[1,2],[1,3],[1,4],[1,5],[12,16],[13,16],[14,16],[15,16],[16,17],[0,2],[2,3],[2,4],[2,5],[11,15],[12,15],[13,15],[14,15],[0,3],[0,4],[13,17],[10,14],[11,14],[12,14],[3,4],[3,5],[4,6],[5,6],[6,7],[6,8],[6,9],[5,7],[7,8],[7,9],[7,10],[8,9],[8,10],[8,11],[9,10],[9,11],[10,12],[11,13],[12,13]]};
function word(L){if(B[L])return B[L];return [...B[7],...word(L-7).map(x=>x+7)];}
for(let L=6;L<=1000;L++){
 if(small[L])continue;
 const w=word(L);
 if(w.length!==L||new Set(w).size!==L||w[0]!==0||w.some(x=>x<0||x>=L))throw Error("vertex");
 for(let i=1;i<=L;i++)if(![3,4].includes(Math.abs((i===L?L:w[i])-w[i-1])))throw Error("length");
}
for(const [ls,G] of Object.entries(small)){
 const L=Number(ls);if(G.length!==Math.ceil(5*L/2)||
   new Set(G.map(e=>e.join(","))).size!==G.length||
   G.some(([a,b])=>a<0||a>=b||b>L||b-a>4))throw Error("bank");
 let min=Infinity;
 for(let mask=1;mask<2**(L-1);mask++){
  let h=x=>x===0||x===L?0:(mask>>(x-1))&1;
  min=Math.min(min,G.filter(([a,b])=>h(a)!==h(b)).length);
 }
 if(min!==5)throw Error("cut");
}
```

For lower bounds, the unrestricted alternating-sign chamber construction in Weil and Fermat furnishes each contracted singleton's opposite-apex witness while preserving residues and span. Thus degree≥5 at all L vertices and total at least ceil(5L/2). At site 1 only H+1 distinct intervals of maximum length H≤L−1 exist, forcing H≥4. Cut decoding corrects every permitted fault combination as before.

For actual consecutive primes this is an all-length upper construction, with necessity currently established by actual witnesses through L=11 only. Nothing here proves the leading wall.

## Three archive transfers
- [S6 duad/syntheme decomposition](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/s6_outer_aut_88.out): suggests two regular cut families with disjoint literal carriers.
- [Signed-domino height transfer](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/koizumi-signed-domino-composable-height-transfer.md): suggests preserving the same terminal port through repeated blocks.
- [Staircase Smith parallel bundles](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/01-canon/theorems/THM-805-tutte-polynomial-of-the-staircase-smith-network-and-the-harmonic-measure-bridge.md): keeps each physical read distinct even after endpoint contraction.
