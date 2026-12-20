# A linear-time band count for two terminal Gilbreath gaps

Combine the [symbolic 65-band classification at row 129](https://github.com/eliottcassidy2000/math/blob/80b878e4ac8bb28252b8ca428ec2143b1e5ffb83/research/heraclitus-gilbreath-row129-two-terminal-input-affine-bands.md) with the [full-apex Pascal continuation for one terminal gap](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md). This gives the two-input large-gap bands without expanding any affine lines or visiting any individual final half-gap.

## General odd-depth theorem

Fix an earlier right diagonal E, row r=2m+1, and its prefix sums S_j=Σ_{i<j}E_i. Append first half-gap x and then y. Write S=S_{2m}, M=max_{i<2m} E_i. If x≥S+M+2, the intermediate diagonal is c_i=x−S_i for i=0,…,2m. Starting with R=1, read the old charges E_{2m−1}, E_{2m−3}, …, E_1 in descending order; require each to satisfy E_j≤R+1, then replace R by R+E_j. This check uses only the odd slots, in addition to the bound on x.

If these conditions hold, the positive integer y giving exactly 1 in row r form m+1 disjoint step-two bands. As functions of x their slopes, in increasing order, are 1,3,…,2m+1. The slope-one band is [x−R,x+R] with the final R. The total number of y in all bands is
```
2(m+1) + Σ_{k=0}^{m−1} (k+1) E_(2k+1).
```
All band endpoints can be output in O(r) arithmetic, as can the cardinality alone. The sufficient threshold S+M+2 need not be sharp.

**Proof.** Invert the last fold at c_{2m}; the active central band is c_{2m}+W with W={−1,1}. Next invert paired centers a=c_i, b=c_{i+1}, in that order of naming but visiting b first. The active band on entry has z=c_{i+2}+w for w∈W=[−R,R] with spacing two. The largest possible R at this stage is 1+S−S_{i+2}, so z≥x−S−1>M.

Each active value always yields a+b+z. These form one new, higher band. The branch a−(b+z)=E_i−z is negative. The other two possibilities require b−z≥0, equivalently w≤E_{i+1}. They form the new active band
```
a + { ±(E_(i+1)−w) : w∈W, w≤E_(i+1) }.
```
The bracket has radius R+E_{i+1}. For E_{i+1}≤R+1 its smallest nonnegative mark is 0 or 1, of the appropriate parity, so there is no internal hole with step two.

At every stage an already escaped band lies above both current centers. In fact the smallest value in the band emitted at the preceding pair is at least c_{i+2}+c_{i+3}+(x−S−1). This exceeds c_i by at least 2(x−S)−1−2M≥3. Earlier bands lie above that one by the order induction. Thus an escaped band has exactly the one continuing preimage a+b+z. Order among escaped bands is preserved, and the gap between the newly emitted band and the active band is at least 2(c_{i+2}−R)≥2(x−S−1)>2. This proves disjointness. The active band's slope stays one; a new band starts at slope three and gains two at every earlier pair. No clipped or discarded branch is counted. Every stage emits exactly R+1 values before the radius update, and the final active band contributes its final R+1. Summing gives the stated weights.

This separates the `odd-slot charge sum`, which controls the first band, from the `weighted odd-slot charge sum`, which controls the whole fiber. Compare the [weighted Riesel capacity cuts](https://github.com/eliottcassidy2000/math/blob/942d422d177b3a20a193a06ac1f93265c1b38017/research/lagrange-brier240-mobile-guard-weighted-lower-cuts.md), where an unweighted incidence count also loses the decisive information, and the [single-input parity interval](https://github.com/eliottcassidy2000/math/blob/387deb81e00d1582b869b895210a95a448e83424/research/weil-gilbreath-row129-entire-terminal-parity-fiber.md), which has no escaped bands when only one raw input moves.

## Full finite prime ancestry, two-gap slice

The [independent exact row-129 radius calculation](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-gilbreath-row129-band-radii-alternating-diagonal.md) gives the same sum at row 129: 130+988=1118. To obtain every endpoint explicitly, the band of slope 2k+1 has center (2k+1)x−Σ_{j=0}^{2k}S_j, since each escaped band receives the sum of the next paired centers. Its radius is 1+Σ_{j≥2k+1, j odd}E_j; for k=m this sum is empty.

Now fix consecutive-prime ancestry starting at 3 and ending at 80,420,113. A sieve, a literal 174-row collar, and a binary Pascal transform generate the exact old diagonal. The raw old tape has 4,692,519 half-gaps. After the two appended gaps, the last odd depth is **4,692,519**, one below the full apex. At this depth the replay gives:

- S=2,345,738, maximum old entry 6.
- For every integer x≥2,345,746, **2,346,260 disjoint bands**, totaling **1,376,364,148,547** positive choices of y giving exactly one.
- The first band is [x−1,173,054, x+1,173,054] in steps of two. The narrowest final band has two marks and slope 4,692,519.
- As a smaller check, row 8,193 has 4,097 bands and 4,169,634 choices per x once x≥4,071.

The count is exact on its asserted half-line. It is not an estimate for how often either synthetic gap occurs between real consecutive primes, and does not cover the even apex, where the terminal pairing has different boundary data.

```js
const output=(()=>{
const X=80420113,S=new Uint8Array((X>>1)+1);S[0]=1;
for(let p=3;p*p<=X;p+=2)if(!S[p>>1])for(let x=p*p;x<=X;x+=2*p)S[x>>1]=1;
const A=new Uint8Array(4800000),B=[];let p0=3,N=0;
for(let p=5;p<=X;p+=2)if(!S[p>>1]){const h=(p-p0)/2;if(h>255)throw Error("gap overflow");A[N++]=h;p0=p;}
if(N!==4692519||p0!==X)throw Error("anchor");
let n=N;for(let r=0;r<174;r++){B.push(A[n-1]);for(let i=0;i<n-1;i++){const d=A[i+1]-A[i];A[i]=d<0?-d:d;}n--;}
const old=A.subarray(0,n);if(old.some(x=>x>1))throw Error("not binary");
old.reverse();
for(let h=1;h<n;h*=2)for(let i=0;i<n;i+=2*h)for(let j=i+h;j<Math.min(i+2*h,n);j++)old[j]^=old[j-h];
const depth=N;
const end=depth-1,get=i=>i<174?B[i]:old[i-174];
let Ssum=0,maxB=0;for(let i=0;i<end;i++){let b=get(i);Ssum+=b;maxB=Math.max(maxB,b);}
let R=1,total=0;for(let k=end-1;k>=1;k-=2){let b=get(k);total+=R+1;if(b>R+1)throw Error(k);R+=b;}total+=R+1;
return {N,end,depth,Ssum,maxB,R,total,bands:(depth+1)/2,sufficient:Ssum+maxB+2,collar:B.slice(0,20)};
})();
if(output.N!==4692519||output.Ssum!==2345738||output.maxB!==6||
 output.R!==1173054||output.total!==1376364148547||
 output.bands!==2346260||output.sufficient!==2345746)throw Error(JSON.stringify(output));
```
