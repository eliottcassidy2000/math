# Fixed sparse K4 probes for two and three erasures

Use the physical 193-mask bank and [Euler's path-count DP](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md). The masks refer to the labelled core with three border vertices and its fixed two-vertex strong wrapper; repeated physical probes are not used.

Two fixed witnesses are:
     
    distance 3 (13 probes): 3139,563,3081,115,531,192,24,3083,83,899,395,2113,1024
    distance 4 (16 probes): 2057,51,1096,1041,3139,3265,897,776,1112,394,139,401,1091,3152,395,200

Across all 2,016 unordered pairs of distinct cores, the first panel has distance histogram for distances 3,…,13 of `50,174,350,416,421,336,169,76,17,6,1`. The second has histogram for distances 4,…,14 of `50,162,291,390,375,332,243,110,47,14,2`. Thus both survive two marked erasures or one silent error; the second also survives three erasures or one silent error plus one erasure. These are fixed upper bounds, not global optimality claims.

## Why it helps to redesign

[Littlewood's distance-2 ten-mask panel](https://github.com/eliottcassidy2000/math/blob/3130ddd859c2b73b330be73da55eb360cca213d3/research/littlewood-chan-pak-k4-fixed-erasure-ten.md) has 154 tight pairs, each requiring one more separating probe. Exhaustively testing the 183 remaining physical masks shows that **four** appended masks are necessary and sufficient to raise that entire panel to distance 3. For example append `0,1024,16,139`; there are 620 successful four-mask sets and none of size at most three. The new 13-probe design is therefore shorter than any extension of the old ten.

I also tested the exact radius-two shortcuts from the two named panels. No nine-mask distance-2 panel retains seven or more masks of the named ten; no twelve-mask distance-3 panel retains ten or more of the new thirteen. Fix the retained subset and compute its sets of pairs at distances d−2 and d−1 for target d. If a pair has any smaller distance, two new masks cannot work. Otherwise both new masks must separate the pairs at d−2, and their union must cover the pairs at d−1. For the ten-mask source this checks 97 eligible retained subsets and 110,173 pairs of added probes; for the thirteen-mask source it checks 109 and 12,241. These are local exclusion neighborhoods, not unrestricted lower bounds.

## Witness replay

With A the physical mask to response word map from Euler’s DP:

```js
const G3=[3139,563,3081,115,531,192,24,3083,83,899,395,2113,1024];
const G4=[2057,51,1096,1041,3139,3265,897,776,1112,394,139,401,1091,3152,395,200];
const cut=(b,i,j)=>Number((b>>BigInt(i)^b>>BigInt(j))&1n);
for(const [D,G] of [[3,G3],[4,G4]]){
 if(new Set(G).size!==G.length||G.some(q=>!A.has(q)))throw Error("physical bank");
 let H=Array(17).fill(0);
 for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)
   H[G.reduce((s,q)=>s+cut(A.get(q),i,j),0)]++;
 if(H.slice(0,D).some(Boolean)||!H[D])throw Error("distance");
 console.log(H.slice(D).filter((v,k,a)=>k<=a.findLastIndex(Boolean)));
}
```

This is a physical-error code on named tournament probes, not the matrix-rank error model in the Tate manuscript and not a Hamilton-count coverage theorem.
