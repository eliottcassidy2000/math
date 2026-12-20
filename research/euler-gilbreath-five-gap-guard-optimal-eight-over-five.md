# The 8/5 guard span is optimal among strict marked patches of at most five gaps

The [two-moving-mark construction](https://github.com/eliottcassidy2000/math/commit/0f734a50b0fb2c37015cca78e20ec330360f65bd) attains \(R(\log R)^{8/5}\). In fact no disjoint full-union admissible bank assembled from **arbitrary** strict two-fold binary patches of at most five positive gaps, with equal span and both endpoints marked at depths zero and one, can beat this order. The patches may use different sign chambers and shapes, not merely different scales in the displayed family. Shared intervals and longer patches are outside the result.

Four gaps or fewer are impossible by the [marked minimality argument](https://github.com/eliottcassidy2000/math/commit/1e9055201124eaad661b68f31dc8b41569fdf492). For five gaps, write the two words as \(x_0,\ldots,x_4\) and \(y_0,\ldots,y_4\). The equal start, two endpoint gaps, and total sum force four common sites: the start, first prefix, fourth prefix, and end. The two residual interior prefixes of each word may add zero, one or two more matches, so the union has seven or eight sites for distinct strict switches. Fix signs for the four first differences in each word, and three signs for matching the signed differences of those first folds. This yields \(2^{11}\) homogeneous linear systems on ten gaps. Keeping a chamber with forced equality of all first-fold values would violate strictness. The finite rank check below gives:

* Without additional shared sites, the gap dimension is at most four.
* If any residual prefix of one mask equals one of the other, the gap dimension is at most three.

The check deliberately includes infeasible sign chambers; the rank bounds do not depend on solving strict positivity. A zero first difference can be assigned either sign, so boundaries are included.

For an admissible bank in span \(H\), at least half its \(R\) patches have span \(O(H/R)=D\), and hence all gap variables bounded by \(D\). On a fixed rank stratum of gap dimension \(s\), all shapes are parametrized by at most \(s\) of the gap variables using fixed rational coefficients. Each nonzero site difference in a stratum is a fixed nonzero linear form in these free coordinates (clear fixed denominators). On strata with a coincidence, use only the distinct marks; a further split according to their equality pattern is a finite operation. The collision divisor factors in the [uniform per-shape upper sieve](https://github.com/eliottcassidy2000/math/commit/0f734a50b0fb2c37015cca78e20ec330360f65bd) have bounded mean over the shape box: solving any nonconstant linear form for one free coordinate gives \(O(D^{s-1})\) tuples per nonzero value, and Hölder handles the finitely many linear forms. Thus, as in the eight-mark family, the bank count satisfies
\[
 R\ll H\left(D^4/(\log H)^8+D^3/(\log H)^7\right).
\]
The summed square-root sieve errors are smaller than the displayed terms. Since \(D=O(H/R)\) and \(H\gg R\), this yields \(H\gg R(\log R)^{8/5}\).

Exact integer replay (row positions zero-based):

~~~js
function rank(B){
 const A=B.map(x=>x.map(BigInt)); let r=0;
 for(let j=0;j<10;j++){
   const i=A.findIndex((x,i)=>i>=r&&x[j]!==0n);
   if(i<0)continue;
   [A[i],A[r]]=[A[r],A[i]];
   for(let k=r+1;k<A.length;k++){
     const w=A[k][j],z=A[r][j];
     if(w)A[k]=A[k].map((x,l)=>z*x-w*A[r][l]);
   }
   r++;
 }
 return r;
}
const v=(i,j)=>Array.from({length:10},(_,k)=>+(k===i)-(k===j));
const diff=(a,b,s=1)=>a.map((x,i)=>x-s*b[i]);
const base=[v(0,5),v(4,9),[1,1,1,1,1,-1,-1,-1,-1,-1]];
const prefix=(i,j)=>Array.from({length:10},(_,k)=>+(k<i)-+(k>=5&&k<5+j));
let M0=0,M1=0;
for(let mask=0;mask<2048;mask++){
 const x=Array.from({length:4},(_,i)=>v(i+1,i).map(z=>mask>>i&1?z:-z));
 const y=Array.from({length:4},(_,i)=>v(i+6,i+5).map(z=>mask>>(i+4)&1?z:-z));
 const L=[...base,diff(x[0],y[0]),diff(x[3],y[3])];
 for(let j=0;j<3;j++)
   L.push(diff(diff(x[j+1],x[j]),diff(y[j+1],y[j]),mask>>(j+8)&1?1:-1));
 function dim(N){
   const r=rank(N);
   return x.every((z,i)=>rank([...N,diff(z,y[i])])===r)?0:10-r;
 }
 M0=Math.max(M0,dim(L));
 for(let i=2;i<=3;i++)for(let j=2;j<=3;j++)M1=Math.max(M1,dim([...L,prefix(i,j)]));
}
if(M0!==4||M1!==3)throw Error([M0,M1]);
~~~

Thus the appropriate budget is sites per translation-plus-shape dimension, but a coincidence changes *both* entries of that ratio. This is an unconditional local admissibility result; actual consecutive-prime realization is still conditional.
