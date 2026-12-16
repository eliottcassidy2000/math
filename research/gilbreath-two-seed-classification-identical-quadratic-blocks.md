# Which repeated quadratic Gilbreath filters retain exactly two seed bits?

Extend [Ramanujan's quadratic carry filter](https://github.com/eliottcassidy2000/math/blob/276b6d6e2f4c5088ddd8075d8b74c350919e60f3/research/ramanujan_gilbreath_quadratic_block_carry_filter.md) without increasing its depth or aperture. In the family of **identical repeated quadratic blocks**, allowing a three-tap lift in each block and an integer-spaced final lift at the first observed row, exactly two formal seed bits can be retained if and only if
- m is even, or
- m is odd and either m+1 or 3m+1 is a power of two.

Here precision is modulo 2^(2m+1); the cap remains (m+1)^2 cells through depth (2m+1)h. This is a classification within a specified filter family, not a lower bound for mixed quadratic blocks, other filters, or consecutive-prime tapes.

## Keep the two address classes distinct

Use a=E^h, U=E^(h/2), S=1+a and L=(E−1)^h for dyadic h≥2. Let T advance by h rows. Subtract the actual late forcing terms when substituting T=L as in the source. Put P=1+6a+a². For Q(a) of degree at most two and R(a) of degree at most 2m, apply
```
(P+4Q−T²)^m + 2^(2m) R
```
to the depth-h row. Its time rows and their maximum offsets are unchanged by these lifts. The coefficient after substituting T=L is divisible by 2^(2m); the earlier comparisons in that first observed row are already even. The remaining seed after division is, over F₂:
```
S · [(SU+Q)^m + R].
```
This follows from (P−L²)/4 ≡ SU mod 2 and L≡S. Any integer-grid part of the seed is divisible by S and can be removed or replaced by S times a degree-at-most-2m polynomial using R. The half-grid part cannot be touched by R. In particular for even m the half-grid part is zero, so one may keep any desired pair of adjacent integer-grid seed positions within range.

For odd m, set t=(m−1)/2. The unalterable half-grid seed is
```
U S² [(a S²)+Q(a)²]^t .
```
It is nonzero, and has even support because it is divisible by S². Thus exactly two seed bits are possible precisely when this part itself has two terms. Removing a monomial, the polynomial must be 1+a^d. Such a binomial has equal multiplicities at all its nonzero roots, and those roots are the full group of roots of unity of odd order d/2^v₂(d).

## Eight quadratic lifts suffice to classify the family

For Q, in binary order 0,1,a,1+a,a²,1+a²,a+a²,1+a+a², the inner polynomial aS²+Q², ignoring monomials, is respectively
```
S²,  1+a+a³,  Phi_3,  S³,
1+a²+a³,  S² Phi_3,  S³,  Phi_5.
```
The two cubics are irreducible over F₂, with three primitive seventh roots each and not the full group; they cannot yield a binomial for t>0. For Phi_3 or Phi_5, equal multiplicities demand t=2, which gives m=5. The mixed S² Phi_3 case would require 2+2t=t and never works for t>0. The two pure powers S² and S³ work exactly when 2+2t=m+1 or 2+3t=(3m+1)/2, respectively, is a power of two. This covers m=5 as well. At t=0 all lifts give the same two half-grid bits.

## Two new concrete settings

- Modulo 32, m=2: retain seed positions 0 and h with nine available cells through depth 5h. Use Q=0 and R=1+a+a³.
- Modulo 2048, m=5: choose Q=1+a, changing the quadratic weights from (1,6,1) to (5,10,1), and R=1+a+...+a⁷. With at most 36 cells through depth 11h, the remaining seed positions are h/2 and 17h/2. The uncorrected weights leave four formal seed bits. At m=9, by contrast, even the best identical quadratic and arbitrary first-row lift leave at least four.

The residue-tree atlas supplied the distinction between [paired residue carries](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) and a scalar valuation; the [odd-composite shared fold strip](https://github.com/eliottcassidy2000/math/commit/8c4ba32ba95d9188a6a8465afd8f91b8e56bc5b9) suggested checking that the repair acts on the same address lane; the [coefficient-digit observability audit](https://github.com/eliottcassidy2000/math/commit/bfc301cd41b0f44cb745a5c7659c7d4c796c4e6d) suggested explicitly classifying the invisible-lift space before optimizing the visible output. None supplies an estimate on the late comparisons of actual prime gaps.

## Replay

Checks 128 odd half-orders and eight full integer polynomial substitutions for the concrete settings.

```js
function mul(a,b){let c=0n;while(b){if(b&1n)c^=a;a<<=1n;b>>=1n;}return c;}
function pow(a,m){let z=1n;while(m){if(m&1)z=mul(z,a);a=mul(a,a);m>>=1;}return z;}
const pc=a=>a.toString(2).replace(/0/g,"").length;
const isPower=x=>x>0&&(x&(x-1))===0;
for(let m=1;m<=255;m+=2){
 const min=Math.min(...Array.from({length:8},(_,q)=>pc(mul(5n,pow(10n^mul(BigInt(q),BigInt(q)),(m-1)/2)))));
 if((min===2)!==(isPower(m+1)||isPower(3*m+1)))throw Error("classification "+m);
}
function pmul(a,b,M){const z=Array(a.length+b.length-1).fill(0n);a.forEach((v,i)=>{if(v)b.forEach((w,j)=>{if(w)z[i+j]=(z[i+j]+v*w)&(M-1n);});});return z;}
function ppow(a,n,M){let z=[1n];while(n){if(n&1)z=pmul(z,a,M);a=pmul(a,a,M);n>>=1;}return z;}
for(const h of [2,4,8,16])for(const [m,Q,R,out] of [
 [2,[],[0,1,3],[0,h]],
 [5,[0,1],[0,1,2,3,4,5,6,7],[h/2,17*h/2]]
]){
 const F=1n<<BigInt(2*m),M=2n*F,L=ppow([-1n,1n],h,M),L2=pmul(L,L,M);
 const P=[...L2].map(x=>-x);P[0]+=1n;P[h]+=6n;P[2*h]+=1n;for(const q of Q)P[q*h]+=4n;
 const A=ppow(P,m,M);for(const r of R)A[r*h]=(A[r*h]+F)&(M-1n);
 if(A.some(x=>x%F!==0n))throw Error("early");
 const B=pmul(A,L,M);if(String(B.flatMap((x,i)=>x===F?[i]:[]))!==String(out))throw Error("seed");
}
```
