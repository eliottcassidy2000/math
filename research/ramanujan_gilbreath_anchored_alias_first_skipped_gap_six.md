# A six-unit first skipped gap in the anchored Gilbreath moment alias

The [cooled prefix through 13](https://github.com/eliottcassidy2000/math/blob/292f722f603200d22f7c8c05da32084e74caa8bf/research/gilbreath-moment-alias-after-six-consecutive-primes.md) uses a large first synthetic gap. Instead, preserve 2,3,5,7,11,13 and use the common continuation **19,23**. The first deviation from the consecutive primes is a gap of **6**, the smallest possible even first deviation that survives the wheel {3,5,7,11}: gap 2 hits 15 and gap 4 is the actual next prime. The next gap is 4. Both tapes still pass that wheel from 13 onward, match any prescribed fixed number of indexed gap moments and gap congruence, and have apices 1 and >1 at every sufficiently large dyadic depth. The tradeoff is explicit: the large gap is shifted to the jump after 23, **not** eliminated.

## Quadratic wheel tail and a cooling pulse

With indices starting at zero, use the gap tape
```
(1,2,2,4,2,6,4,C+6,2C+6,3C+6,…).
```
The labels after 23 are 23+6j+Cj(j+1)/2 for j≥0. The congruence C≡8 mod 1155 gives a nonzero value for each j modulo 3,5,7,11 by direct residue checking. This replaces the old requirement that the entire ramp use zero gaps modulo the wheel. Take C even. The first differences on the arithmetic part become C, but the bridge from gap 4 to C+6 has difference C+2. Thus row two begins (1,2,0,2,2,C,2,0,…); the last nonzero 2 is fixed under all further folds while no late edit has reached it.

A general local reason for the quadratic tail is worth recording. With two initial places P_1 and ℓ=P_1+g, use a jump of difference C+2 and then increments C. The resulting labels after ℓ are ℓ+j(g+2)+Cj(j+1)/2. At an odd wheel prime the discriminant, viewed as a monic quadratic in C, is (C+2(g+2))²−8Cℓ. It has discriminant 64ℓ(P_1−2). When ℓ and P_1−2 are units, it is nondegenerate and some C makes its value a nonsquare. One elementary count is that for any nonzero D the equation y²=x²−D has p−1 points by factoring (x−y)(x+y)=D; hence the sum of Legendre symbols of x²−D is −1. Completing the square gives the stated existence. The chosen C is a unit, since C=0 gives a square. CRT can prescribe these local slopes at once; for our bridge P_1=19, ℓ=23 this condition holds at every prime in the selected wheel. C≡8 is just a convenient explicit solution.

To cool a strip, descend from its fixed rightmost 2. Once the neighbor on the right stays within [0,2], it cannot be eventually all zero: that would force the same of every entry to its right, contradicting the fixed 2. While the current entry exceeds 2 it subtracts this bounded neighbor and must eventually enter [0,2]; once there it stays. By induction the strip cools. The initial leading odd gap and the even remaining gaps force the first column odd forever, so the cooled baseline has apex 1.

## Late edit and exact comparison

Fix m≥1 and M≥1. At indices n−m,…,n add A times the coefficients of z^(n−m)(z−1)^m; let the resulting signed coefficient tape be c. Take A divisible by 2, M and 1155 and bigger than 2^(m+8). Then the indexed moments of degrees 0 through m−1 agree, the gap congruence modulo M is unchanged, and all actual labels keep their wheel residues. Take C in the above allowed progression larger than A times the biggest absolute successive difference of c, so the edited first differences in the tail remain positive before taking their absolute values. For n sufficiently large all gaps are positive.

Initialize the proxy at row two by |Δ²c|, where Δ² is the *signed* second difference and the absolute value is applied only afterward. From that row onward the true edited entries on columns ≥7 are exactly A times the proxy under ordinary absolute folding: row one increments there were positive, the unedited slope C cancels at row two, and columns ≥7 never depend on the columns to their left. In general this proxy is not obtained by folding c twice with absolute values. By row n−m−7 the left strip still agrees with the cooled baseline, and the comparison row of c is zero on columns 0,…,6 by finite propagation. The two full rows therefore differ in supremum norm by at most 2. Each of the remaining m+7 folds at most doubles that error. Modulo 2 the proxy's starting row is Δ²c, and each later fold reduces to Δ. At dyadic n, Δ^n reads only the two endpoint bits of c, hence the comparison apex is odd and at least one. The true edited apex is at least A−2^(m+8)>1. It is odd because its first gap is still odd and all others are even.

## Literal replay

For m=4, M=8, A=9240, C=92408 and n=65,536 the common strip cools by row 46,206 and the apices are **1 and 9,225**. The same apices replay at dyadic depths 131,072, 262,144 and 524,288. The following linear-time replay tracks only the seven-entry left strip and a right band containing the entire moving edit before the two meet; between them row two onward is zero. It checks every label residue, not just the first few.
```js
function test(n,C,A){
 const g=[1,2,2,4,2,6,4],c=[1,-4,6,-4,1],ps=[3,5,7,11];
 const gap=j=>j<7?g[j]:(j-6)*C+6;
 const out=[];for(let b=0;b<=1;b++){let a=Array.from({length:n+1},(_,j)=>gap(j)+(b&&j>=n-4?A*c[j-(n-4)]:0));let rem=ps.map(p=>2%p);
 for(let j=0;j<=n;j++){rem=rem.map((u,k)=>(u+a[j])%ps[k]);if(j>=4&&rem.some(x=>x===0))throw Error([j,b]);}
 for(let k=0;k<2;k++)for(let j=0;j<n-k;j++)a[j]=Math.abs(a[j+1]-a[j]);
 let cool=null;
 for(let L=n-1;L>1;L--){if(cool===null&&a.slice(0,7).every(x=>x<=2))cool=n+1-L;
  let e=Math.min(7,L-1);
  for(let j=0;j<e;j++)a[j]=Math.abs(a[j+1]-a[j]);
  for(let j=Math.max(e,L-9);j<L-1;j++)a[j]=Math.abs(a[j+1]-a[j]);
 }out.push([a[0],cool]);}
 return out;
}
if(JSON.stringify(test(65536,92408,9240))!=="[[1,46206],[9225,46206]]")
 throw Error("short bridge replay");
```
This matches only the genuine prefix through 13. It intentionally skips 17 and, after 23, jumps by C+6. No assertion about extending the true prime sequence follows.
