# Higher intersections and sharp omission budgets for cyclic Lucas windows

The [pairwise clique theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/1a153c0c83fd448fc436a587c5eb3bb0fd605889/research/gilbreath-odd-lucas-clique-cover-and-unbounded-rounding-loss.md) has an exact higher-order extension. Let N=p^m and A be the integer residues whose digits a_j lie in [0,d_j]. Put b=max_j(p−1−d_j), the largest number of forbidden residues on one digit. If b>0, **the smallest number of distinct translated windows with empty common intersection is K=ceil(p/b)**. If b=0, every window is the full carrier.

**Lower bound.** To find a common site X for k<K windows, choose its digits from the units digit upwards. Once the lower digits of X are fixed, the borrow in subtracting each window start is known at the next digit. Thus that window forbids at most b residues for the next digit of X. Since kb<p, the union of its forbidden residues cannot fill the digit. Continue through the most significant digit; higher digits need not affect lower choices. This works for arbitrary radix p≥2; primality is needed only for interpreting the digit set as Lucas support.

**Upper bound.** Choose a digit j attaining b. Take starts that are multiples of p^j, with j-th digits selected so that the forbidden cyclic intervals of length b begin at 0,b,2b,…,(K−1)b. Those intervals cover the digit. No borrow from lower places is possible with these starts (their lower digits are zero), so no common site exists. The starts are distinct because (K−1)b<p.

## Exact near-full fault budgets

Let s=|A|. Each site has s possible reports. To keep at least s−t, an omission family may not have t+1 omitted windows meeting anywhere. Therefore, for 0≤t≤K−2 the minimum is **N−t**, and **every** family of t omissions attains it. At t=K−1, at least K starts can be omitted: use the empty-intersection witness. The threshold is sharp. The same argument for independent residue classes applies if low zero digits force the supports into separate cosets.

If starts carry positive prices, in the exact N−t regime omit the t most expensive starts; with unavailable starts, include all of those among the omissions, then omit the most expensive remaining starts to fill the quota. More than t unavailable starts makes the target impossible. This differs from the [weighted trie for exact uniform levels](https://github.com/eliottcassidy2000/math/blob/e21ad1321602cddd33a9103194182115f2f7f92e/research/gilbreath-lucas-weighted-nested-banks-and-interval-roundup.md), which keeps exact coverage rather than a lower bound.

For instance, in radix 5 with every digit 3, s=4^m and K=5. Three omissions are the most possible when every site must retain s−3 reports. At m=4 the exact budget is 622 instead of the rounded counting lower bound 618; for growing m their difference is floor(3(5/4)^m)−3. No condition about exact uniform coverage was used.

## The next two budgets at width 42 in radix 3

At d=41=(1112) in radix 3, s=24 and N=81. The general theorem gives 80 reads for 23-fold coverage. The next two exact values by exhaustive search are **76 for 22-fold** and **72 for 21-fold** coverage. Thus five or nine omitted starts, respectively, are feasible, but six or ten are not. The rounded lower bounds are 75 and 71.

The small exhaustive replay works directly with the 81-site bitsets. Translate one omitted start to zero; this loses no potential witness. Store H[r] as the sites already hit at least r+1 times. Adding a window b updates it to H[r] union (b intersect H[r−1]); reject if b meets H[t−1]. Iterate through sorted starts, and no branch with too few remaining starts can complete. Incidence counting gives the starting upper bound for the number of omitted starts.

```js
const run=()=>{
const best=[];
for(const t of [1,2,3]){
 const N=81,Z=Array.from({length:N},(_,i)=>i),A=Z.filter(x=>Math.floor(x/3)%3<2&&Math.floor(x/9)%3<2&&Math.floor(x/27)<2);
 const S=Z.map(x=>A.reduce((a,y)=>a|1n<<BigInt((x+y)%N),0n));let nodes=0;
 function find(H,can,left,path){
   nodes++;
   if(!left)return path;if(can.length<left)return null;
   for(let i=0;i<=can.length-left;i++){
     const j=can[i],b=S[j];
     if(b&H[t-1])continue;
     const K=H.map((x,r)=>r?x|(b&H[r-1]):x|b);
     const C=can.slice(i+1).filter(a=>!(S[a]&K[t-1]));
     const w=find(K,C,left-1,[...path,j]);if(w)return w;
   }return null;
 }
 const H=[S[0],...Array(t-1).fill(0n)];
 for(let k=Math.floor(t*N/A.length);k>0;k--){
   const path=find(H,Z.slice(1),k-1,[0]);if(path){best.push([k,path,nodes]);break;}
 }
}
return best;
};
if(JSON.stringify(run())!=="[[1,[0],3],[5,[0,3,24,42,60],3473],[9,[0,3,18,24,36,42,48,60,66],1285938]]")throw Error("width 42 replay");
```

For the exhibited maximizing sets all starts happen to be multiples of three. A quotient proof of optimality would have to allow repeated projected starts, because distinct physical starts can occupy the same coarse position. This is the [same distinction between retaining and projecting labels](https://github.com/eliottcassidy2000/abstract-structures/blob/4f282875ff01e1027aeb5ddb4ede62ad8cb4a73d/abstract-concepts/sticky-versus-refreshed-fibers-under-symmetric-compression.md) that changes fault identifiability in the Witt model. These are indexed window budgets, not consequences about consecutive prime gaps or the fixed prime-2 wall.

## Two more width-42 tiers by projecting only the top low-digit layer

The exact budgets at coverage 20 and 19 are **68 and 66**. At 20, omit the 13 starts 0,6,…,72. This meets the incidence upper bound 13 on omissions. At 19, one feasible 15-start omission set is

    0,1,4,7,15,19,21,25,33,39,45,49,61,64,67.

To exclude 16 omissions, write A={0,1,2}+3D where D is the set of ternary submasks of (111) on the 27-site circle. At target site 3x+2, a start 3u+i hits exactly when x−u belongs to D, independently of i=0,1,2; the units digit never borrows. Thus the projection of an admissible omission bank is a **multiset** on 27 sites, with at most three copies per start and at most five hits at each site. The exact search below excludes 16 tokens even in that relaxed projection. The exhibited 15-start set verifies the opposite direction on the physical circle; it need not be inferred from a projected witness. This is one more instance where forgetting the phase simplifies an exclusion but cannot justify an existence claim.

```js
const search=()=>{
const Z=Array.from({length:27},(_,i)=>i),A=Z.filter(i=>i%3<=1&&Math.floor(i/3)%3<=1&&Math.floor(i/9)<=1),B=Z.map(x=>A.reduce((m,a)=>m|(1n<<BigInt((x+a)%27)),0n));
const out=[];
for(const t of [5]){
 let counter=0;
 function go(H,can,lo,left,path){
  counter++;if(!left)return path;if(3*can.length<left)return null;
  for(let i=lo;i<can.length;i++){
   const a=can[i],b=B[a];if(b&H[t-1])continue;
   const r=H.map((x,r)=>r?x|(b&H[r-1]):x|b);
   const again=path.filter(x=>x===a).length<2;
   const C=can.slice(i+(again?0:1)).filter(x=>!(B[x]&r[t-1]));
   const z=go(r,C,0,left-1,[...path,a]);if(z)return z;
  }
  return null;
 }
 const H=[B[0],...Array(t-1).fill(0n)];
 for(let k=Math.floor(t*27/8);k>=1;k--){const w=go(H,Z,0,k-1,[0]);if(w){out.push({t,k,w,counter});break;}}
}
return out;
};
const t=search()[0];
if(t.k!==15||t.counter!==40998435)throw Error("projected upper bound");
const S=Array.from({length:81},(_,i)=>i).filter(x=>Math.floor(x/3)%3<2&&Math.floor(x/9)%3<2&&Math.floor(x/27)<2);
for(const [omitted,cap] of [[Array.from({length:13},(_,j)=>6*j),4],[[0,1,4,7,15,19,21,25,33,39,45,49,61,64,67],5]]){
 for(let x=0;x<81;x++)if(omitted.filter(b=>S.includes((x-b+81)%81)).length>cap)throw Error("physical lift");
}
```
