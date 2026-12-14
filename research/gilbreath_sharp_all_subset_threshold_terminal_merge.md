# The sharp all-subsets threshold for a Gilbreath winner mask

[Euclid's atlas entry on unknown prime-slot selections](https://github.com/eliottcassidy2000/abstract-structures/blob/e9510ef7a04afadcadca306b384ef0eec304f2b8/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) distinguishes reading a realized patch from prescribing its winners. The [position-by-position bound](https://github.com/eliottcassidy2000/math/commit/8666861efb2896176180489fe90dcf709011d31f) then witnesses each comparison separately by making an end gap large. That amplification is not necessary: the preceding winning rows make the end gap a linear coordinate.

**Theorem.** For every m≥3 the least pool size forcing any common winner mask on all m-subsets to be strictly monochromatic (all left or all right) is exactly **m+1**. For a pool of size m+1 it suffices to read two endpoint deletions and one adaptively chosen interior deletion. The two endpoint and two near-endpoint deletions suffice without adaptivity (with possible redundancy).

## Proof

Let the pool be p_0<…<p_m and write D_j for the m-entry list obtained by omitting p_j. For any list use its successive positive gaps as row zero. In each later row put the absolute difference of the two parents, and mark +, −, or 0 according to the sign of right minus left.

If D_0 and D_m agree on the full mask, every row of that mask is constant across positions. Indeed, a comparison on an interval fully inside their overlap appears in both lists, with its position shifted by one. In any row having at least two cells this identifies all neighboring marks. A row of length one is already constant.

If the first row is tied, both endpoint lists have constant gaps, and their overlaps imply that all pool gaps equal some b>0. D_(m−1) then replaces its final gap b by 2b compared with D_m, giving a first-row right win at the last cell. So the third read rejects a common tied first row.

Suppose the first-row mark is + and D_(m−1) agrees with D_m and D_0. If row r≥2 is the first row whose mark is not +, all rows of parent depth 0 through r−1 in D_m and D_(m−1) are ordinary forward differences of their gap lists (with Δg_i=g_(i+1)−g_i). Write L,R for the left and right parents of the final cell of row r in D_m. In D_(m−1) the underlying gap list changes only by adding the positive final pool gap h=p_m−p_(m−1) to its last coordinate. That coordinate has coefficient zero in L and +1 in R (the last coefficient in every forward difference). The new parents are exactly L,R+h. The positive preceding rows in D_m also give R≥0 and L≤g_(m−2), its final input gap: to obtain any entry one subtracts a nonnegative left parent from the right parent and can bound it by the rightmost input gap. Finally D_0's last first-row right win says h>g_(m−2). Thus R+h>L, contradicting agreement at the final cell of row r. For a first-row left win, reverse and negate the pool; the same argument reads D_1 instead. This proves the three-read adaptive statement and the all-subsets theorem at m+1, and using any m+1 subpool proves it for larger pools.

At m=3 a three-term arithmetic progression has the sole tied mask. At each m≥4 take successive gaps 4,6,7,… (of length m−1). Its first two comparisons win right, but the next level compares 2 with 1 and wins left. A pool of size m has only one m-subset. This proves sharpness.

## Consequence and scope

For an arbitrary P≥m+1 pool, a particular mask other than all-right or all-left occurs on at most a fraction m/(m+1) of its m-subsets: inside every (m+1)-subset at least one deletion misses the mask, and double counting gives the bound. This is a uniform frequency ceiling, not asserted sharp. The proof uses interval locality and the terminal coefficient on an already certified branch. It does not choose slots in a prime-block existence theorem or imply prime-3 wall persistence.

## Finite replay

Checks the adaptive test on 87,372 pools and the lower-bound examples:
```js
const mask=P=>{
 let g=P.slice(1).map((z,i)=>z-P[i]), s=[];
 while(g.length>1){let d=g.slice(1).map((z,i)=>z-g[i]);s.push(d.map(Math.sign));g=d.map(Math.abs);}
 return s;
};
const same=(A,B)=>JSON.stringify(A)===JSON.stringify(B);
const omit=(P,i)=>P.filter((_,j)=>i!==j);
let pools=0,passes=0;
function check(g){
 const P=[0];for(const u of g)P.push(P[P.length-1]+u);
 const m=g.length,A=mask(omit(P,m)),B=mask(omit(P,0));
 pools++;
 if(!same(A,B))return;
 const dir=A[0][0];
 if(!same(A,mask(omit(P,dir===-1?1:m-1))))return;
 if(!dir||A.some(R=>R.some(c=>c!==dir)))throw Error(JSON.stringify(g));
 passes++;
}
for(let m=3;m<=8;m++){
 const walk=g=>{if(g.length===m){check(g);return;}for(let z=1;z<=4;z++)walk([...g,z]);};
 walk([]);
 const h=Array.from({length:m},(_,i)=>4**i);check(h);check(h.slice().reverse());
 const g=Array.from({length:m-1},(_,i)=>i===0?4:i===1?6:6+i-1);
 const P=[0];for(const u of g)P.push(P[P.length-1]+u);
 const A=mask(P);
 if(m===3?!same(mask([0,1,2]),[[0]]):!(A[0][0]===1&&A[1][0]===-1))throw Error('sharpness');
}
console.log({pools,passes});
```

## How many deletions a seam can cost

The endpoint-overlap argument is quantitative without any agreement assumption. In row r≥1 (first comparison row r=1), let the prescribed marks at positions i and i+1 differ, with zero-based i. For any omissions d≤i and e≥i+r+3, the same pool interval p_(i+1),…,p_(i+r+2) gives position i of D_d and position i+1 of D_e. The two omission groups cannot both contain a successful deletion. The prescribed mask thus misses at least **min(i+1,m−i−r−2)** deletions. This beats the one-miss bound for interior shallow seams, and by counting supersets also bounds frequency on all m-subsets of any larger pool by 1 minus this number divided by m+1.

All the seam tests combine in a simple interval rule. A mismatch (r,i) forbids any successful pair d,e with d≤i and e≥i+r+3. If such a pair is forbidden it stays forbidden when the interval [d,e] grows. Consequently any nonempty set of successful omissions sits inside an interval [d,e] containing **no** forbidden pair; it is enough to test its two endpoints. The length of the longest such interval is the exact capacity of the seam constraints alone (the whole interval is compatible), and an upper bound for actual success. This also captures joint effects of several seams; it is not a realizability claim. The terminal-merge test above supplies a separate one-miss bound when the seam tests are silent.

The [concurrent atlas proof of the sharp all-subsets threshold](https://github.com/eliottcassidy2000/abstract-structures/commit/fc0b7ac14c8ded00fbe9b15e3cc540269216e15a) uses the same positivity bootstrap at each cell; [another independent proof](https://github.com/eliottcassidy2000/math/blob/d1c327d718a24b64a79285d2486c034f374dbcf1/research/gilbreath_one_spare_sharp_all_subset_winner_masks_20261214.md) also gets the three-read test. The quantitative seam count above is a separate conclusion.

The following checks 8,031,876 mismatched adjacencies in realized omission masks from 87,296 pools.
```js
const rowMask=P=>{
 let g=P.slice(1).map((z,i)=>z-P[i]), out=[];
 while(g.length>1){let d=g.slice(1).map((z,i)=>z-g[i]);out.push(d.map(Math.sign));g=d.map(Math.abs);}
 return out;
};
let count=0,pools=0;
for(let m=4;m<=8;m++){
 const walk=g=>{
  if(g.length<m){for(let z=1;z<=4;z++)walk([...g,z]);return;}
  const P=[0];for(const h of g)P.push(P[P.length-1]+h);
  const cards=P.map((_,j)=>rowMask(P.filter((_,i)=>i!==j)));
  const groups=new Map();for(const a of cards){const key=JSON.stringify(a);groups.set(key,(groups.get(key)||0)+1);}
  for(const [k,n] of groups){
   const a=JSON.parse(k);
   for(let r=1;r<=a.length;r++)for(let i=0;i+1<a[r-1].length;i++)if(a[r-1][i]!==a[r-1][i+1]){
     if(m+1-n<Math.min(i+1,m-i-r-2))throw Error(k);
     count++;
   }
  }
  pools++;
 };
 walk([]);
}
console.log({pools,count});
```
