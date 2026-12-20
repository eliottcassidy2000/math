# Even-apex completion of the two-gap Gilbreath band law

The [odd-depth band calculus](https://github.com/eliottcassidy2000/math/blob/6c6d19d28c6f239d8b2528dd84544d64d628ba6f/research/weil-gilbreath-two-gap-bands-to-the-last-odd-row.md) has a moving slope-one central band. At even depth the center is stationary instead, because the backward pass starts with the single target 1 rather than one unmatched center.

## Even-depth theorem

Take r=2m, old charges E_0,…,E_(2m−2), prefix sums S_i, S=S_(2m−1), and M=max E_i. Fix the penultimate half-gap x≥S+2M+2, so the next right diagonal is c_i=x−S_i. In reverse, start R=1 and read the even slots E_(2m−2), E_(2m−4), …, E_0. For each slot require E_i≤R+1 and then let R←R+E_i. Under these conditions the positive final half-gaps y that give 1 at row r form m+1 disjoint step-two bands. The low band has slope zero, contains the positive integers up to R of parity R, and has ceil(R/2) marks. A stage before the radius update creates a moving band with R+1 marks. The moving bands have slopes 2,4,…,2m and together contribute
```
2m + Σ_{k=0}^{m−1} k E_(2k).
```
The count for the even slots is intentionally weighted differently from the odd case.

**Proof.** Before reversing centers b=c_(i+1) and a=c_i, the active values z are the nonnegative members of the symmetric step-two interval [−R,R]. Here R≤1+S−S_(i+1) and b−R≥x−S−1. Hence b±z are both available. The resulting high band is a+b±z, a whole step-two translate of the symmetric interval. The resulting low band is the nonnegative part of E_i±z, since a−b=E_i. If E_i≤R+1 this reaches the appropriate central parity value with no holes and extends to R+E_i. The gap from low to high is at least 2(b−R)>2. A band emitted at the previous pair has its minimum at least c_(i+2)+x−S−1. It exceeds c_i by at least x−S−1−2M≥1; all older high bands lie above it. Thus all previously escaped bands have just the pure translation z↦z+a+b at this stage. This proves disjointness and the slope law. Count each moving emission before the update, then count only the positive marks of the final low band. All recurrences are linear in the depth, not in the cardinality of the fiber.

In particular the moving band of slope 2k+2 has center (2k+2)x−Σ_{j=0}^{2k+1}S_j and radius 1+Σ_{j≥2k+2, j even}E_j. Sufficient x is not asserted to be the best threshold.

## The actual fixed ancestry and its full apex

Fix the consecutive primes from 3 through 80,420,113. Their old tape has 4,692,519 half-gaps. The binary Pascal transform after the same independently verified row-174 collar now supplies the entire old diagonal, including its last entry. At the full apex **4,692,520** after the two inserts the results are:

- S=2,345,738, M=6. For every first half-gap x≥**2,345,752**, exactly **1,375,051,397,221** positive final half-gaps give 1.
- The stationary low band consists of every positive even y≤**1,172,686**, with **586,343** marks. The remaining **1,375,050,810,878** marks occur in moving bands; together with the low band there are **2,346,261** bands.
- Compare the [large row-8192 whole-interval envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/eb7573e3c0fad50a822e47d6a86c8a1b33f4ef1c/abstract-concepts/gilbreath-row8192-all-penultimate-gaps-and-fano-equality.md): once the whole interval no longer collapses, a stationary low band and moving high bands can still be certified exactly.

This is a full-depth statement for one actual earlier ancestry and synthetic terminal replacements. No primality, consecutive-prime occurrence, or uniform gap conclusion is asserted for the replacement pairs.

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
const depth=N+1,m=depth/2,end=depth-1,get=i=>i<174?B[i]:old[i-174];
let Ssum=0,maxB=0;for(let i=0;i<end;i++){let b=get(i);Ssum+=b;maxB=Math.max(maxB,b);}
let R=1,hi=0;for(let i=depth-2;i>=0;i-=2){let b=get(i);hi+=R+1;if(b>R+1)throw Error(i);R+=b;}
const low=Math.ceil(R/2);
return {N,depth,Ssum,maxB,R,total:hi+low,low,hi,bands:m+1,sufficient:Ssum+2*maxB+2};
})();
if(output.N!==4692519||output.depth!==4692520||output.Ssum!==2345738||
 output.maxB!==6||output.R!==1172686||output.total!==1375051397221||
 output.low!==586343||output.bands!==2346261||output.sufficient!==2345752)
 throw Error(JSON.stringify(output));
```
