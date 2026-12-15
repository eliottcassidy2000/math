# The anchored moment alias survives any fixed wheel

In the [rounded-lattice countermodel](https://github.com/eliottcassidy2000/math/blob/9bf6204ff065555b833b2a4b050c5e0762be79a4/research/gilbreath-anchored-moment-alias-nearest-lattice.md), the odd tail omits a residue at every odd prime, but the omitted class need not be zero. Here the two synthetic tapes both start at 2,3, have the same prescribed finite gap moments and fixed pointwise gap congruence, and avoid **zero in every specified wheel prime after the three-label prefix**. They still have odd apices 1 and >1 at every sufficiently large dyadic depth.

Fix m≥1, modulus M≥1 and a finite list W of odd wheel primes. Enlarge W to include all odd primes through 2m+3 and choose a prime r beyond it. Set A=r−3, an even integer. Choose an even T>m+3 with C=TA divisible by M and by all primes in W. Use the baseline gaps indexed 0 through n,
```
a = (1, A, C, 2C, 3C, …),    bᵢ = aᵢ + C cᵢ,
Σ cᵢ zⁱ = z^(n−m)(z−1)^m.
```
Take n a sufficiently large power of 2. The standard moment argument gives equality through degree m−1, and each gap and corresponding label match mod M. Positive gaps are automatic for large n and are O_(W,m,M,r)(n). The common prefix of labels is 2,3,r. Every later label is congruent to r at all specified primes, so after 3 the labels pass the wheel at the **fixed** anchor. Away from the wheel the odd baseline label tail from r onward is the quadratic r+Cj(j+1)/2, occupying at most (p+1)/2 classes at each odd prime. The label 3 plus the m changed cumulative sites cannot fill all omitted classes for p>2m+3, so the odd tails also continue to share an omitted class there. At 2 all tail labels are odd.

## The boundary and the quotient

For the baseline, row 2 is (C−2A+1,A,0,…). Subsequent rows preserve the second entry A and evolve the first by x↦|x−A|. The leading entry first reaches 1 by row T=C/A, and thereafter equals 1 on even rows and A−1 on odd rows. Thus the baseline has apex 1 at the chosen n.

Define an integer comparison row w by taking D^T of
```
(0,0,1,2,3,…) + c
```
and changing its first entry from 1 to 0. This first entry really is 1 before the change: the unedited proxy gives (1,0,0,…) from its second row on, and the edit cannot touch the first two entries by row T if n−m>T+1. For the modified tape b at row T, entries from column 2 onward equal C times the uncorrected proxy because their past cones avoid the first two exceptional gaps. The same equality remains true for those columns at every later row. Column 1 at row T is A in the true row and zero in the proxy; its error remains at most A under folding with the exact columns.

For column 0, until just before row n−m the edit has not entered the cone. The corrected proxy then has leading entry zero, while the true baseline leading entry is at most A. From row n−m onward, the error can increase by at most A per step, because column 1 has error at most A and absolute difference is 1-Lipschitz in the signed difference. At the apex the error is therefore at most (m+2)A. This estimate uses the corrected comparison row only after time T.

By Rule 90, the *uncorrected* proxy at depth n reads 0+(n−1+1), an even sum. The single leading edit at row T flips its parity at the final apex: a first-coordinate change propagates to the first coordinate at every depth with coefficient one. The corrected integer proxy's apex is therefore odd, hence at least 1. The modified true apex is at least C−(m+2)A>1. It is odd because its first gap is odd and every subsequent gap is even.

For example r=773, m=4, M=8 and T=24 give C=18480. The labels after 3 avoid zero mod 3,5,7,11, and at depths 32,64,128,256 the exact apices are 1 and 13861. This is **not** a consecutive-prime prefix: r is deliberately beyond the specified wheel and primes between 3 and r were skipped. The unresolved transfer is to preserve the true initial primes and then to impose actual primality and consecutiveness, not just a larger fixed wheel.

```js
function check(m,M,n,r,T,wheel){
 const A=r-3,C=T*A;
 if(T%2||T<=m+3||n-m<=T+1||n&(n-1)||C%M||wheel.some(p=>p>=r||C%p))throw Error("parameters");
 const a=Array.from({length:n+1},(_,i)=>i===0?1:i===1?A:C*(i-1)), c=a.map(()=>0);let ch=1;
 for(let j=0;j<=m;j++){c[n-m+j]=((m-j)%2?-1:1)*ch;ch=ch*(m-j)/(j+1);}
 const b=a.map((x,i)=>x+C*c[i]);
 if(b.some(x=>x<=0))throw Error("nonpositive");
 const tolabels=x=>{const t=[2];for(const g of x)t.push(t.at(-1)+g);return t;};
 for(const x of [a,b])if(tolabels(x).slice(2).some(z=>wheel.some(p=>z%p===0)))throw Error("wheel");
 const D=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 let u=a,v=b,w=a.map((x,i)=>Math.round(x/C)+c[i]);
 for(let h=0;h<T;h++){u=D(u);v=D(v);w=D(w);}
 if(u[0]!==1||v[0]!==1||v[1]!==A||w[0]!==1||w[1]!==0)throw Error("splice");
 w[0]=0;
 for(let h=T;h<n;h++){u=D(u);v=D(v);w=D(w);}
 if(u[0]!==1||w[0]%2!==1||Math.abs(v[0]-C*w[0])>(m+2)*A)throw Error("apex");
 return [C,u[0],v[0],w[0]];
}
for(const n of [32,64,128,256])
 if(String(check(4,8,n,773,24,[3,5,7,11]))!=="18480,1,13861,1")
  throw Error("fixture "+n);
```
