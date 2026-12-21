# Exact same-shore saturation in the row155 named loss problem

In [the six named loss problem](https://github.com/eliottcassidy2000/math/blob/3dfd853c9867c11d2b1a501cfa88a8eea4c29e1b/research/heraclitus-gilbreath-row155-six-named-distance-budgets.md), hold the 184 other distances at least 3030. Allow only two named weak pairs to lose distance, and let s be the smaller allowance.

* For two pairs in the same anchored triple, the exact minimum is **5982 − min(s,67)**, at every allowance. Giving more than 67 to both can never help.
* For two pairs in different anchored triples, the exact minimum is **5982 − min(s,92)** for 0<=s<=93. For larger s, a bank with all 22 free deletions cannot save past 92 further reads, but replacing some free deletions might help: the unconditional number of deletions is at most min(22+s,68+floor(s/2),135).

Cyclic permutations of each marked triple and the simultaneous shore exchange preserve the four affine circuits, so it suffices to handle masks firing on weak labels 0 and 1 (mask 3 in six-label space), and 0 and 3 (mask 9). Every allowed deletion is either one of the 22 cuts with zero weak support or a cut with exactly the indicated two hits, by even parity.

Focus on the twelve nonweak pairs whose post-free-deletion slack is 46. The 22 free cuts hit each such pair 21 times, and 21 of those cuts hit every one of them (the remaining one hits none). The two-hit type 3 splits into 21 low and 106 high masks. On those twelve guards the 21 have one common four-hit vector and the 106 its complementary eight-hit vector. If t of the 21 common free deletions are withheld, a high guard allows at most 46+t high masks, so total deletions cannot exceed (22−t)+21+(46+t)=89. The 67-mask witness below attains 89 with all free deletions. Its subsets handle smaller s.

Type 9 instead splits 132/132 into complementary six-hit vectors. Each half has capacity at most 46+t from the guards. Hence total deletions <=22−t+min(s,92+2t) with 0<=t<=21, giving the cross-shore upper bounds. The 92-mask witness below attains the bound for s<=93 by taking appropriate subsets and keeping all free deletions. Neither result needs fixed distances among the other pairs; they can exceed 3030.

## Five additional universally valid savings

For every vector of six allowances, the matching formula 5982−N now holds for N<=50 (previously 45). Choose a matching of N weak-label stubs and sample its required number of masks uniformly without replacement from each corresponding two-hit type. Different types are disjoint. Only guards of capacity 46 (12 pairs) and 48 (8 pairs) can fail when N<=50. The largest within-type fractions of masks hitting those guards are respectively 106/127 and 78/127. For t>=1, sampling n masks without replacement in a type with fraction p gives E[t^X]<=(1-p+pt)^n: the elementary symmetric mean of the n-fold products of the population entries (1 or t) is at most their arithmetic mean to the nth power. Multiply across types and use Markov. The exact rational union bound is
    12 ((21+106*3)/127)^50 / 3^47 + 8 ((49+78*30)/127)^50 / 30^49 < 1.
Thus at least one choice meets every guard. The matching upper bound already excludes more deletions.

## Finite certificate and exact replay

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const W=[[8,6],[8,18],[8,19],[0,10],[0,13],[0,14]];
const same=[19231,21279,22815,23071,23326,25375,26911,27167,27422,28959,29215,29470,30751,31006,31262,31507,31509,31511,31513,31515,31517,22843,31292,20543,28979,29237,31028,25397,30781,25150,24894,21309,31026,28981,29243,29496,27189,31284,25395,19259,31282,31288,23099,19251,21305,28734,27448,22839,21303,29245,16703,16959,21307,23350,27442,21301,17214,31036,30771,24639,25405,21054,27191,23354,29239,29492,27450];
const cross=[31457,21484,19179,27368,29665,22759,18919,29420,18915,16878,27108,29162,19175,19434,29418,22763,26853,30948,17385,27617,21476,25321,19171,25319,27372,21478,25576,27362,25317,16623,19181,29416,17381,26861,19426,21480,23020,29410,29154,31712,19430,28901,20971,29412,20969,23274,23236,19400,28867,28877,19398,25287,21189,17353,16591,21442,25548,30914,30924,22723,31425,25029,29378,22731,25293,27338,26825,23242,25540,18891,21197,25027,25285,20935,19394,23244,24782,19402,30916,25544,21193,20937,19147,21191,20941,18638,18887,22729,29130,21446,20686,17102];
function b(x){let p=0;while(x){x&=x-1;p^=1}return p}
const all=Array.from({length:32768},(_,m)=>m).filter(m=>C.reduce((s,x)=>s+b(x&m),0)===10);
const g=Array.from({length:64},()=>[]);
for (const m of all)g[W.reduce((s,[i,j],k)=>s+(b(m&(C[i]^C[j]))<<k),0)].push(m);
const guards=[],guards48=[];
for(let i=0;i<20;i++)for(let j=0;j<i;j++){
  let x=C[i]^C[j];
  if(W.some(([u,v])=>(i===u&&j===v)||(i===v&&j===u)))continue;
  let cap=all.reduce((s,m)=>s+b(m&x),0)-g[0].reduce((s,m)=>s+b(m&x),0)-3030;
  if(cap===46)guards.push(x); else if(cap===48)guards48.push(x);
  else if(cap<50)throw Error("guard");
  for(let [G,n,k] of [[same,67,3],[cross,92,9]]){
    if(G.length!==n||new Set(G).size!==n||G.some(m=>!g[k].includes(m)))throw Error("witness");
    if(G.reduce((s,m)=>s+b(m&x),0)>cap)throw Error("distance");
  }
}
if(g[0].length!==22||guards.length!==12||guards48.length!==8)throw Error("counts");
const profile=G=>Object.entries(G.reduce((a,m)=>{const k=guards.map(x=>b(m&x)).join("");a[k]=(a[k]||0)+1;return a},{}));
if(profile(g[0]).every(([k,n])=>!(n===21&&k==="1".repeat(12))))throw Error("free");
for(const [id,short,long,weight] of [[3,21,106,4],[9,132,132,6]]){
  const q=profile(g[id]).sort((a,b)=>a[1]-b[1]);
  if(q.length!==2||q[0][1]!==short||q[1][1]!==long||q[0][0].split("1").length-1!==weight
     ||q[0][0].split("").some((x,i)=>x===q[1][0][i]))throw Error("profile");
}
for(let t=1;t<64;t++)if(t.toString(2).split("1").length===3){
  for(let [G,u] of [[guards,106],[guards48,78]])for(let x of G)
    if(127*g[t].reduce((s,m)=>s+b(m&x),0)>u*g[t].length)throw Error("fraction");
}
if(12n*339n**50n*30n**49n+8n*2389n**50n*3n**47n>=127n**50n*3n**47n*30n**49n)throw Error("union bound");
```
The row155 language is finite; this is not prime renewal.
