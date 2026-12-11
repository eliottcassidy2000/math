# Single-spike spectra: infinite prime-power families and a factor-budget bound

Write n=2m+1 for the size of an odd transitive tournament. Use [Nemenyi's single-spike observer](https://github.com/eliottcassidy2000/math/commit/7b18072ae81124b68e3ad67c696edf5fd4c9ed93) in the signed cyclic gauge and retain the two full flipped spectra and the marked center bit. For **every prime power m≥4 with prime base other than 3**, these data recover the binary attachment. In particular this works for arbitrarily large n=2^r+1, as well as for every n=2p+1 with prime p≥5. This is not a claim about finding a new Fermat prime, arbitrary odd sizes, or a physical Rule 30 trajectory.

More generally for every m≥4 the number of irreducible rational factors of the single-spike square polynomial is at most
```
ω(m) + 1_(9 divides m).
```
Here ω(m) is the number of distinct prime divisors. After the center bit, at most ω(m)+1_(9|m)−1 further attachment bits are therefore sufficient, when their locations may be chosen after seeing the spectra. The bound need not be sharp.

## 1. The spectral polynomial has a sparse Cayley lift

Let P(z)=((z+1)^n+(z−1)^n)/2 and extend the parent by the single-spike observer. The characteristic is P_B(z)=zP(z)+(n−4)P(z)/z+(4/n)P'(z)=Q_n(z²), as proved in the linked note. Substitute z=(t+1)/(t−1). Direct substitution gives the integral reciprocal polynomial
```
B_n(t) = (t−1)^(n+1) P_B((t+1)/(t−1)) / 2^n
       = [ b_m(t) + t^(n+2) b_m(1/t) ] / (t+1),
b_m(t) = (m+t)(t−1)^2+2t
       = t³+(m−2)t²+(3−2m)t+m.
```
The numerator is divisible by t+1 since n+2 is odd. B_n is reciprocal of degree n+1 with initial and terminal coefficients m, 3−3m, 4m−5 in outward-to-inward order (n≥7). It is primitive: for n≥7 the numerator has coefficient 1 at t³ and no overlapping contribution there. All roots of B_n lie on the unit circle by the skew spectrum and the Cayley transform. The point t=1 is not a root, and t=−1 corresponds to z=0, not a root: the extended observer has a nonzero parent-kernel component, so P_B(0)=(n−2)^2>0.

## 2. No cyclotomic factor for n≥9

Suppose ζ is a root of unity and a root of B_n, with ζ≠±1. Put h=2−ζ−ζ⁻¹. From the numerator, after dividing by ζ,
```
m h(1+ζ^n) = 2(1+ζ^n) − h(ζ+ζ^(n−1)).
```
If 1+ζ^n=0 the equation forces ζ=ζ⁻¹, which was excluded. Thus h(1+ζ^n) is a nonzero algebraic integer. Its norm is a nonzero integer, so at some Galois conjugate its absolute value is at least one. At that same conjugate the entire right side is at most 2·2+4·2=12, giving **m≤12**. No estimate on the order of ζ was needed for this all-size obstruction.

The remaining m≤12 are an exact finite test. Any cyclotomic factor Φ_d has φ(d)≤26, which implies d≤2·26²=1352 (φ(d)≥√(d/2) factor by factor). The replay enumerates that bank; the only pairs (n,d) are (3,8), (5,6), and (7,8). Hence B_n has no cyclotomic factor for n≥9. A monic integer factor of B_n would necessarily have only roots of unity: for each integral root on the unit circle, the polynomials of the powers of its conjugates are monic of bounded degree with uniformly bounded integer coefficients, so their possible roots form a finite set. Consequently **every rational irreducible factor, made primitive integral, has a nonunit leading coefficient**.

## 3. A reduction at each prime pays for the nonmonic factors

For a prime p dividing m, reducing B_n modulo p loses exactly one degree when p≠3: its next coefficient 3−3m is then a unit. At p=3 the loss is exactly two, since 4m−5 is a unit. In a factorization into primitive integer factors, every factor with p dividing its leading coefficient loses at least one degree on reduction; none vanishes identically by primitivity. Their degree losses add. Also their leading valuations add to v_p(m), so the p=3 allowance is at most min(2,v₃(m)). Every factor must be charged to some prime because it is nonmonic. The stated budget follows.

In particular for m an allowed prime power, B_n is irreducible over Q. The invertible rational Cayley change preserves the factor count connecting B_n to P_B; composing Q_n with z² can only increase its number of factors. Therefore Q_n is irreducible in these families, proving the marked-observer result from the spectral-square criterion.

For the general bit-budget claim, the odd spectral difference determines the antisymmetric sheet. The symmetric sheet is a linear image of a choice of signs of the roots of F² in the κ rational field factors of Q_n. Thus all its candidates lie in a rational linear subspace of dimension ≤κ. The center coordinate, which is nonzero and purely symmetric, reduces the dimension of the remaining affine space by at least one. A basis of coordinate restrictions on its translation space uses at most κ−1 other bits and separates the full fiber. This is a rank bound after seeing the record, not a prewired bit count or an efficient field-factorization algorithm.

## Archive draws and finite replay

* [Cayley–Delannoy transform](https://github.com/eliottcassidy2000/math/commit/f87e90820a423c737921d0c9b6790ee3e741759e) uses the same fractional-linear coordinate to expose a simpler polynomial representation. Here it puts every spectral root on the unit circle.
* [The tournament degree-drop theorem](https://github.com/eliottcassidy2000/math/commit/5687d76c1c1fe69e7ba217917d737937df668203) separates a leading-coefficient defect from all later coefficients. Here the modular degree loss counts how many primitive factors can spend a prime in their leading term.
* [An adjacent even norm and Fermat multiplicity](https://github.com/eliottcassidy2000/math/commit/fd41e7edf7359f896482f7ddcea2c04dc11db092) uses a norm to expose an integer constraint invisible over just one embedding. Here the nonzero norm supplies a conjugate of absolute value at least one and makes the cyclotomic cutoff uniform.

The replay checks 6,000 integer substitutions for the Cayley identity, the three low coefficients, and the exact cyclotomic inventory through n=25.

```javascript

function bin(n,k){let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b}
function characteristic(n){const m=(n-1)/2,P=Array(m+2).fill(0n);for(let j=0;j<=m;j++){const i=m-j,b=bin(n,2*j);P[i+1]+=b;P[i]+=BigInt(n-4)*b+4n*bin(n-1,2*j);}return P;}

function B(n){
 const m=BigInt((n-1)/2),b=[m,3n-2n*m,m-2n,1n],a=Array(n+3).fill(0n);
 for(let i=0;i<4;i++){a[i]+=b[i];a[n+2-i]+=b[i];}
 const q=Array(n+2).fill(0n);for(let i=0;i<=n+1;i++)q[i]=a[i]-(q[i-1]??0n);
 if(q.at(-1)!==a.at(-1))throw Error("divide");
 return q;
}
function div(A,F){let a=A.slice(), q=Array(Math.max(0,a.length-F.length+1)).fill(0n);
 for(let i=a.length-1;i>=F.length-1;i--){
  const c=a[i],s=i-F.length+1;q[s]=c;
  if(c)for(let j=0;j<F.length;j++)a[s+j]-=c*F[j];
 }
 return [q,a.some(x=>x!==0n)];
}
const max=2*26**2, phi=[null];
for(let d=1;d<=max;d++){
 let A=Array(d+1).fill(0n);A[0]=-1n;A[d]=1n;
 for(let e=1;e<d;e++)if(d%e===0){const [q,fail]=div(A,phi[e]);if(fail)throw Error("cyclotomic");A=q;}
 phi.push(A);
}
let special=[];
for(let n=3;n<=25;n+=2){
 const F=B(n),bad=[];
 for(let d=1;d<=max;d++)if(phi[d].length<=F.length&&!div(F,phi[d])[1])bad.push(d);
 if(bad.length)special.push([n,bad]);
}
function at(A,t){let s=0n;for(let i=A.length-1;i>=0;i--)s=s*t+A[i];return s;}
let evaluated=0;
for(let n=3;n<=151;n+=2){
 const F=B(n),Q=characteristic(n),M=n+1;
 for(let t=-4;t<=n-2;t++){
  const x=BigInt(t+1),y=BigInt(t-1);
  let s=0n;for(let i=0;i<Q.length;i++)s+=Q[i]*x**BigInt(2*i)*y**BigInt(M-2*i);
  if(s!==(1n<<BigInt(n))*at(F,BigInt(t)))throw Error("Cayley");evaluated++;
 }
 if(n>=7&&F[n]!==3n-3n*F[n+1]||n>=7&&F[n-1]!==4n*F[n+1]-5n)throw Error("leading");
}
console.log({special,evaluated});
```
