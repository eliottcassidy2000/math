# An asymmetric search filter: no rank-five field block on a parameter hyperplane

Both ordinary cyclic and asymmetric witnesses remain open after the [twist and transposition exclusions](./littlewood-rank-six-seven-probe-no-leg-permuting-symmetry.md). Here is a restriction that requires no symmetry of the whole corner: **no 5×5 compression of a passing rank-six corner can restrict on a parameter hyperplane to multiplication in F₃₂**, up to arbitrary independent linear identifications of that hyperplane and the two compressed spaces. This excludes building an asymmetric seven-probe witness by extending such a field block in one parameter dimension. It does not rule out general asymmetric constructions.

## An even-count compression test

For any fixed 5×5 compression D of a rank-five corner B, its determinant equals the product of the two corresponding coordinates of the null partners k(v), l(v). This is the relevant entry of adj B(v), or its transform under a fixed change of charts. Both coordinates are balanced on the 64 addresses, and each takes value 1 at exactly 32 of them. Moreover their product has degree at most five, because it is a 5×5 minor in the linear entries of B. It sums to zero on the six-dimensional parameter cube. Consequently the invertible compression count is one of **2,4,…,32**: the two supports each have size 32 in just 63 nonzero addresses, so their even intersection is nonempty. This supplies a general screen on asymmetric candidates.

## The full-field hyperplane leaves just four normalized complements

If D(w,0) is multiplication by w in F₃₂, in fixed charts write D(w,1)=M_w+R. The hyperplane already contributes 31 invertible compressions; hence the other half contributes exactly one. For x≠0, R(x)/x ranges over exactly 31 values, since these are the singular parameters. Thus those 31 ratios are all different.

Replace the complement register w by w+R(1) in the odd half, so R(1)=0. Choose a field generator u in F₂[u]/(u⁵+u²+1); R(u) cannot be zero. Scaling the output and w together gives R(u)=1. The remaining three basis images each have 32 choices. The exact exhaustive loop below leaves **four** maps, namely scalar multiples of x^(2^i)+x for each i=1,2,3,4, normalized at u. Absorbing a scalar multiplication back into w and rescaling the output lets us take R(x)=x^(2^i). Transposition with respect to the binary trace pairing swaps Frobenius i with 5−i and preserves M_w, so one could restrict to i=1,2; we include i=3 too in the check below.

```javascript
function mul(a,b) {
  let y=0;
  while(b){if(b&1)y^=a;b>>=1;a<<=1;if(a&32)a^=37;}
  return y;
}
function pow(x,n) {
  let y=1;
  while(n){if(n&1)y=mul(y,x);x=mul(x,x);n>>=1;}
  return y;
}
const inv=Array.from({length:32},(_,x)=>x?pow(x,30):0);
const ans=[];
for(let a=0;a<32;a++)for(let b=0;b<32;b++)for(let c=0;c<32;c++){
  const f=x=>(x&2?1:0)^(x&4?a:0)^(x&8?b:0)^(x&16?c:0);
  if(new Set(Array.from({length:31},(_,j)=>mul(f(j+1),inv[j+1]))).size!==31)continue;
  const types=[1,2,3,4].filter(i=>{
    const scale=inv[pow(2,2**i)^2];
    return Array.from({length:32},(_,x)=>f(x)===mul(scale,pow(x,2**i)^x)).every(Boolean);
  });
  ans.push([a,b,c,...types]);
}
if(JSON.stringify(ans)!==JSON.stringify([[6,28,23,1],[15,5,20,3],[18,12,22,2],[25,21,28,4]]))
  throw Error("field compression census differs");
```

## A border degree contradiction, without symmetry of B

Write B in blocks with the field compression D in the lower-right and column C(w,t)=Σ_{j=0}^4 c_j w^(2^j)+t c_* from its outside input coordinate (the five entries below the top-left scalar). Since the compression is invertible on 32 addresses, its invertibility support is the entire support of each marked null-partner coordinate. In particular, at every singular nonzero address both original null partners lie inside the retained five-dimensional spaces.

For z≠0 let w=z^(2^i−1), so that D(w,1) kills z and its left kernel under the trace pairing is z^(−2^i). The full left null partner lies in the compressed dual space, so it annihilates C(w,1). Therefore
```
Tr( sum_j c_j z^((2^i−1)2^j−2^i) + c_* z^(−2^i) )=0
```
on all of F₃₂×. The exponent orbits under doubling modulo 31, listed by their least members for j=0,1,2,3,4,* respectively, are
```
i=1: 15,0,1,3,7,15
i=2: 15,1,1,5,11,15
i=3: 15,3,5,3,11,15
```
In each case the c₄ orbit occurs only once and has size five. Expanding the trace as a reduced polynomial on the 31 nonzero field elements forces c₄=0. The i=4 case is the transpose of i=1, with the role of the two 7×7 scalar border receipts exchanged.

At nonzero (w,0) the right null vector of B is (1,C(w,0)/w). With c₄=0 its coordinates have degree at most three on the five binary variables w, since the terms are w^(2^j−1) with j≤3; use the same polynomial at zero. The outer scalar receipt from the 7×7 bank is linear in w and must pair with that vector to give 1 at all nonzero w. It is zero at zero because the receipt is linear. The result would be the nonzero-address indicator on five bits, of degree five, although the displayed product has degree at most four. Contradiction.
