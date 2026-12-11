# The totient of usable single-flip spectral observers

[Heraclitus' transitive bank](https://github.com/eliottcassidy2000/math/commit/73e63717f3e8cbfff297fadaba772d5b51f52ecd) uses the all-plus observer and its first-coordinate flip. In fact all possible coordinates can be classified exactly. For a transitive parent of size n, keep the all-plus observer and flip coordinate j∈{1,...,n} in the second observer.

* If n is even, **every j works**: the two odd-moment banks span all n directions.
* If n is odd, set g=gcd(n,2j−1). After setting aside the intrinsic kernel, exactly (g−1)/2 real directions are lost. Thus exactly φ(n) choices of j work.

This is a statement about recovering the full real linear attachment from marked arc reversals, with one known coordinate for the kernel at odd order when the bank is otherwise full. A rank defect does not automatically mean a collision among binary attachments. Switching or relabeling the parent transports the physical observers, so the same classification applies in the transported coordinate frame.

## Spectral calculation

Let q range over q^n=−1, and use the transitive eigenvector with coordinates 1,q,...,q^(n−1). The projection coefficient of the all-plus observer is 2/(1−q), up to complex conjugation. The ratio for the flipped observer is
[
1-(1-q)q^{j-1}.
]
It is real precisely when the imaginary part of q^j−q^(j−1) is zero. At q=e^(iθ) this is 2 sin(θ/2) cos((2j−1)θ/2). The sine is never zero. Thus failure on that plane is exactly q^(2j−1)=−1. The kernel q=−1 in odd order is excluded from the nonzero planes.

The order of any q with q^n=−1 is 2d with d dividing n and n/d odd. For even n, d is even, so no odd power of q can be −1. For odd n let g=gcd(n,2j−1). Both quotients by g are odd, so the simultaneous root conditions are equivalent to q^g=−1 (use Bézout coefficients whose sum is odd). There are g roots, of which one is the kernel; the other g−1 form conjugate pairs. Each such plane loses exactly one real direction because the all-plus coefficient is nonzero. At odd n, the residues 2j−1 cover all classes mod n, so precisely φ(n) give g=1.

More generally a sign observer obtained by flipping a set J from all-plus succeeds with the all-plus observer iff the anti-reciprocal polynomial associated to F_J(x)=(1−x)Σ_(j∈J)x^(j−1) has no common root with x^n+1 other than the excluded kernel root: on the unit circle, F_J(q) is real iff F_J(q)=F_J(q^-1). This gives an exact polynomial gcd test, not a numerical comparison of nearly parallel observers.

## Independent finite rank replay

The following checks every single flip, including the predicted rank defects, directly in the odd-moment matrix over F_1009, for n=2,...,40. Since 1009 is larger than these n and odd, the cyclotomic roots are distinct over the algebraic closure; the calculation is in the same split two-direction blocks with the involution q↦q^-1.

~~~js
const p=1009, mod=x=>(x%p+p)%p;
function rank(A,n){
 let r=0;
 for(let c=0;c<n;c++){
  const i=A.findIndex((w,j)=>j>=r&&w[c]);if(i<0)continue;
  [A[i],A[r]]=[A[r],A[i]];let a=1;
  while(mod(a*A[r][c])!==1)a++;
  for(let j=r+1;j<A.length;j++)if(A[j][c]){
   const t=mod(a*A[j][c]);for(let k=c;k<n;k++)A[j][k]=mod(A[j][k]-t*A[r][k]);
  }
  r++;
 }
 return r;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checked=0;
for(let n=2;n<=40;n++){
 const mul=w=>w.map((_,i)=>mod(w.reduce((s,z,j)=>s+Math.sign(j-i)*z,0)));
 const chain=w=>{let m=mul(w),r=[];for(let i=0;i<(n>>1);i++){r.push(m);m=mul(mul(m));}return r;};
 const base=chain(Array(n).fill(1));
 for(let j=1;j<=n;j++){
  const rows=[...base,...chain(Array.from({length:n},(_,i)=>i+1===j?-1:1))].map(x=>x.slice());
  const want=n%2?n-1-(gcd(n,2*j-1)-1)/2:n;
  if(rank(rows,n)!==want)throw Error([n,j,want]);
  checked++;
 }
}
if(checked!==819)throw Error(checked);
~~~
