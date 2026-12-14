# The exact zero branch in the wild clock kernel, and a shorter general test

This sharpens the zero-augmentation half of [the finite recognition theorem](https://github.com/eliottcassidy2000/math/blob/019c0729e008e19d393e2a4ff4b413f093edd5d6/research/rule90_general_prime_clock_frobenius_finite_recognition_20261214.md), independently of the [unit-branch stopping digit](https://github.com/eliottcassidy2000/abstract-structures/blob/d4fc91efed357947fda66a5dfc4564be7176574a/abstract-concepts/rule90-clock-sharp-unit-frobenius-digits-and-mod4-count.md).

Use a single unramified tame factor O. Write D=p^s, E=D/p, φ=D−E and R=O[J]/(J^D−1). Use σ(J)=J^p with coefficient Frobenius. Let π=ζ_D−1 be the primitive uniformizer, normalized by v_π(p)=φ.

## Budget the precise seam, not a whole extra digit

The lower clock J^E=1 and the primitive factor J=ζ_D glue over O[ζ_D]/(ζ_D^E−1), where the ideal on the primitive side has uniformizer order **E**. This follows from the two monic factors J^E−1 and Φ_D and the usual intersection exact sequence. To prove U divisible by p^e, it is sufficient that the lower image is divisible by p^(e+1) and the primitive valuation is at least eφ+E: both divided images then vanish at the seam. The primitive side does not have to be divisible by p^(e+1).

If σ(U)=U^p modulo p^r and the augmentation is zero modulo p, its augmentation vanishes modulo p^r. Iterating the equation s times gives U^D=0 modulo p^r. Thus the primitive valuation is at least ceil(r φ/D). The condition

    r ≥ eD + (D−1)/(p−1)

forces that lower bound to be at least eφ+E: it is equivalent to r > eD+(D−p)/(p−1). The lower image solves the same equation on D/p rails and its inductive bound for divisibility by p^(e+1) is smaller by eD(1−1/p). The one-rail base case is augmentation itself. In particular the zero seed is recognized by precision **D+(D−1)/(p−1)**, instead of 2D. For odd p this saves a proportion of the precision bound; for binary clocks it saves one digit. No claim of sharpness is made for general approximate solutions.

## Exact law when the lower clock is already zero integrally

Suppose now U projects to zero over O on the lower clock and has nonzero seed. Write U=(J^E−1)Q with deg Q<φ, and let d be the multiplicity of J=1 in its nonzero residue Q mod p. Because d<φ, reduction in the primitive factor gives v_π(Q(ζ_D))=d. Consequently v_π(U(ζ_D))=E+d. Also σ(U)=0 identically. A power U^p, whose lower component is zero, is divisible by p^r on the full lattice **if and only if** its primitive valuation is at least rφ+E, by the same seam. Thus the last precision at which the *supplied integral U* passes is exactly

    floor((p(E+d)−E)/φ) = 1 + floor(p d/φ).

Every d=0,…,φ−1 occurs (take Q=(J−1)^d). Hence the maximal false precision on this exact-kernel chart is p−1 on the p-clock and p on all larger cyclic p-power clocks. For a given residue seed this also applies to any integral lift satisfying the exact lower-zero constraint, since d depends only on the residue. Longer survival in the unrestricted zero-augmentation branch really needs a hidden nonzero lower-clock lift, not just the primitive ramification.

The following replay multiplies actual cyclic polynomials over the integers for every multiplicity at the indicated small powers. Neither result supplies a global shtuka or a statement about the prime wall.

```js
function mul(a,b){let n=a.length,c=Array(n).fill(0n);for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])c[(i+j)%n]+=a[i]*b[j];return c;}
function val(x,p){if(!x)return Infinity;let r=0;while(x%p===0n){x/=p;r++;}return r;}
let checked=0;
for(const [p,s] of [[2,1],[2,2],[2,3],[2,4],[3,1],[3,2],[5,1],[5,2],[7,1]]){
 const D=p**s,E=D/p,f=D-E,P=BigInt(p),X=Array(D).fill(0n),G=X.slice();X[0]=-1n;X[1]=1n;G[0]=-1n;G[E]=1n;let U=G;
 for(let d=0;d<f;d++){
  const sigma=Array(D).fill(0n);for(let i=0;i<D;i++)sigma[(p*i)%D]+=U[i];if(sigma.some(Boolean))throw Error("lower projection");
  let Z=Array(D).fill(0n);Z[0]=1n;for(let k=0;k<p;k++)Z=mul(Z,U);
  const v=Math.min(...Z.map(x=>val(x,P)));
  if(v!==1+Math.floor(p*d/f))throw Error([p,s,d,v]);
  U=mul(U,X);checked++;
 }
}
console.log(checked);
```
