# Exact asymptotic cost of literal Rule 90 frames on 18 shapes

A returned frame is a single named Rule 90 cell, with no XOR pooling. Repeated copies of a frame are allowed, and errors affect returned copies. On the homogeneous cap-14 59-label chart there are 18 shapes. Write N₁(d) for the minimum number of returned frames giving binary distance at least d.

**Theorem.** The literal-frame slope is exactly
$$
  c = 46121875261199215 / 23233658300619386
    = 1.985131857602… .
$$
More precisely N₁(d)=cd+O(1), and the excess over the affine part is eventually periodic with a certified (not necessarily minimal) period D=1057625665415120422988098450976. It is zero on multiples of D. This is strictly costlier than the [pair-pooled optimum](https://github.com/eliottcassidy2000/math/blob/123ba86f33a5b18076cdb10eba9f4673a636c734/research/gilbreath_homogeneous_59_pair_pooled_all_distances_20261214.md), whose slope is 17/9. In fact one tap per frame cannot achieve the unrestricted frame optimum at any even distance d≥10 or odd distance d≥17. Two inputs per returned frame are therefore necessary and sufficient for frame-optimal protection in that range. These are errors on transmitted frames, not errors in a physical input reused by multiple frames.

## Cut prices and periodicity

For each literal cell take its 18-bit truth table. It partitions the shapes, and its cut incidence vector records whether it separates each of the 153 unordered pairs. Repetition means selecting nonnegative integer multiplicities of these literal cuts. The fractional cover problem asks for one unit of separation per pair at minimum total weight, and its dual assigns nonnegative prices to pairs so that a single literal cut costs at most 1. These are finite linear programs; the replay certifies equality of one explicit primal solution and one explicit dual solution with exact integer arithmetic, not by relying on a numerical optimum.

The dual makes cd a lower bound for every d. Multiply the primal by its common denominator D to obtain an integral block of length cD and distance at least D. In fact the minimum is exactly D by the dual and a positive-price tight pair. Concatenation with that block gives N₁(d+D)≤N₁(d)+cD. On each residue class modulo D the integer N₁(r+qD)−q(cD) is nonincreasing and bounded below, so it stabilizes. This proves the additive error and eventual periodicity. A block that exactly attains the rational slope must have distance divisible by the denominator of c in lowest terms; we do not identify the least attainable period.

To compare against the unrestricted frame optimum, check even d=10,12,…,26 and odd d=17,19,…,33 using the exact coefficient. All larger distances follow by adding 18: the unrestricted length then increases by 34, strictly less than 18c. The result is a chart-level example where a universal three-cell dictionary, an optimal two-cell dictionary, and the literal one-cell dictionary have three distinct meanings.

Archive applications: [Balancing in the Paley noisy-Tate chart](https://github.com/eliottcassidy2000/abstract-structures/commit/0e815cfa51258140b5981312f99cdcd1670d69ac) suggests treating measurements as cuts; [periodic-core transport](https://github.com/eliottcassidy2000/abstract-structures/commit/269f158aa68808bf06045c748418f695e7cbb500) suggests building a repeatable marked return; [integral simplex seam presentation](https://github.com/eliottcassidy2000/abstract-structures/commit/7fd927395e7aa97f9e89ff73d1a2f73a0c72eac0) motivates separating the rational price from its integral transport period.

## Exact verification

Take the [pinned 59-label replay](https://github.com/eliottcassidy2000/math/blob/7c5b474f9beac384b3476c061186cee39e3d5e16/research/replay_gilbreath_homogeneous_59_universal_three_optimal_two_20261214.js) through the definition of its literal-cell Map M, before `const C=[...M.keys()]`. Append this. Pair order is increasing larger index, then increasing smaller index. The explicit row and column selections are enough to reconstruct both rational witnesses. A column and its binary complement have identical pair incidence.

```js

function solve(A,n){
 A=A.map(r=>r.map(BigInt));let den=1n;
 for(let j=0;j<n;j++){
  let k=j;while(k<A.length&&A[k][j]===0n)k++;if(k===A.length)throw Error("singular");
  [A[j],A[k]]=[A[k],A[j]];
  const p=A[j][j];
  for(let i=j+1;i<A.length;i++){let a=A[i][j];for(let s=j+1;s<=n;s++){
   let z=A[i][s]*p-a*A[j][s];if(z%den)throw Error("noninteger");A[i][s]=z/den;
  }A[i][j]=0n;}
  den=p;
 }
 const out=[];
 for(let i=n-1;i>=0;i--){
  let a=den*A[i][n];for(let j=i+1;j<n;j++)a-=A[i][j]*out[j];
  if(a%A[i][i])throw Error("not divisible");out[i]=a/A[i][i];
 }
 if(den<0n){den=-den;return [den,out.map(x=>-x)];}
 return [den,out];
}

const ok=x=>{if(!x)throw Error("certificate");};
const pair=[];for(let i=0;i<18;i++)for(let j=0;j<i;j++)pair.push([i,j]);
const cut=(i,m)=>((m>>pair[i][0])^(m>>pair[i][1]))&1;
const XP=[113585,49719,84954,11316,74622,14226,109971,110810,130222,26550,83077,91370,81538,43175,116121,51258,15740,19039,87495,99641,5375,1502,51910,75430,117285,94297,65141,127477,46903,121421,101294,46037,63115,88325,113281,96635,54306,50146,51577,61272,7909,27287,91561,48486,80784,69940,48233,8303,91932,103344,114812,43336,25886,102384,7630,15288,35927,29853,72929,115196,69585,120384,130306,96796,65448,94116,114971,124434,74511,13398,64578,14625,107361,47490,72398,6611,62145,94968,101960,116327,77657,47206,40092,17306,122246,22412,33532,15482,17379,49405,68527,92260,24422,41934,23361,14156,32334,81763,112560,31103,47217,86587,82897,118878,12585,3319,44359,97366,103979,16764,87004,73648];
const YP=[0,1,2,4,6,7,8,9,10,11,13,14,15,16,17,18,19,20,21,22,25,27,28,31,32,33,34,35,36,38,39,44,46,47,50,52,53,54,55,56,57,59,61,62,63,64,65,66,68,69,72,73,74,75,76,77,78,79,82,84,85,86,87,88,89,91,92,93,94,95,96,97,98,100,101,104,105,106,108,109,111,112,114,115,116,117,118,119,120,121,123,124,125,127,128,129,130,132,133,134,135,137,138,140,141,142,144,146,147,150,151];
const TP=[0,1,2,4,6,7,8,9,10,11,13,14,15,16,17,18,19,20,21,22,25,27,28,31,32,33,34,35,36,38,39,44,46,47,50,52,53,54,55,56,57,59,61,62,63,64,65,66,68,69,72,73,74,75,76,77,78,79,82,84,85,86,87,88,89,90,91,92,93,94,95,96,97,98,100,101,104,105,106,108,109,111,112,114,115,116,117,118,119,120,121,123,124,125,127,128,129,130,132,133,134,135,137,138,140,141,142,144,146,147,150,151];
const TD=[115196,158799,17379,147172,74622,154782,226216,193616,17306,213657,47206,13398,246661,48233,50146,189214,5375,160849,122246,77657,24422,113281,218968,81538,16764,212738,31103,247518,73648,148558,80784,214653,186734,33532,40092,116121,44359,74511,159759,15740,91932,88325,101960,7630,214926,228611,81763,131837,7909,83077,96635,94968,162502,249558,43336,258824,192558,253840,102384,197565,179246,177189,164777,11316,197002,235593,117285,118878,19039,92260,246855,220209,91561,152172,175556,232290,51577,215240,210885,65448,175139,145816,247917,75430,229809,114812,49719,168027,149583,54306,46037,22412,124434,103979,127477,192203,170773,6611,14156,63115,131921,87495,61272,120384,23361,199998,260641,236257,189745,51910,94297,165347,234856,151333,121421];
const [d1,X]=solve(TP.map(i=>[...XP.map(m=>cut(i,m)),1]),XP.length);
const [d2,Y]=solve(TD.map(m=>[...YP.map(i=>cut(i,m)),1]),YP.length);
const live=m=>M.has(m)||M.has(262143^m);
ok(XP.every(live)&&TD.every(live));
ok(X.every(x=>x>=0n)&&Y.every(x=>x>=0n));
const dot=(a,f)=>a.reduce((s,x,j)=>s+x*BigInt(f(j)),0n);
ok(pair.every((_,i)=>dot(X,j=>cut(i,XP[j]))>=d1));
ok([...M.keys()].every(m=>dot(Y,j=>cut(YP[j],m))<=d2));
const s1=dot(X,()=>1),s2=dot(Y,()=>1);
ok(s1*d2===s2*d1);
ok(s1*23233658300619386n===d1*46121875261199215n);
const gcd=(a,b)=>b?gcd(b,a%b):a;
ok(d1/X.reduce(gcd,d1)===1057625665415120422988098450976n);
for(const u of [10,17])for(let d=u;d<u+18;d+=2){
 const n=d&1?Math.ceil(17*(d+1)/9)-1:Math.ceil(17*d/9);
 ok(BigInt(n)*d1 < BigInt(d)*s1);
}
```
