# A stationary Rule 30 block has a nonperiodic inherited term

This concerns the fixed one-cell orbit in the [Rule 30 prizes](https://rule30prize.org/), not an inverse problem or a moving-edge observation. It follows the [all-rule atlas](https://github.com/eliottcassidy2000/math/blob/a064f4882d73213ddb612a9222975e0a093a50a8/research/fermat-wolfram-256-rule30-gilbreath-edge-atlas.md). The distinction between cancellations in actual trajectories and superposing Rule 30 updates is also central to the [exact staircase front](https://github.com/eliottcassidy2000/math/blob/a6c61ff7f53a972dfd671f71550858bf5edffe12/research/rule30-transparent-staircase-exact-defect-front.md). We superpose only terms in a forced linear equation.

Work over F₂. Let X encode position, L=1+X+X⁻¹, A the true row at a cut time a, and R a bound on |position| in A. Rule 30 updates by L plus S(u)_i=u_i u_(i+1). For a power-of-two block size B and a smaller power-of-two q, assume B≥R+q. For block j≥0 and lane 0≤r<q, XOR the stationary center at times a+jB+r+kq for 0≤k<B/q. Then

    actual read(j,r) = 1_{v₂(j+1) even} P_r(A) + F_(j,r)
    P_r(A) = sum of coefficients at x≡q mod 2q in L^r A.

Here F_(j,r) is the contribution of the true sources at all times ≥a to the indicated reads (including earlier blocks). The split uses Duhamel and no independence of the sources. Explicitly, put V_0=0, V_(h+1)=L V_h+S(u_(a+h)); then F_(j,r) is the XOR of [X⁰]V_(jB+r+kq).

## Why the inherited clock is exact

The lane kernel is
`K=Σ_(k<B/q)L^(qk)=(1+L^q)^(B/q−1)=(X^q+X⁻q)^(B/q−1)`.
The first identity after the sum is the characteristic-two geometric sum for power-of-two length; the second is Frobenius. This is literally a Rule 90 kernel at scale q. All its taps occur, at positions q (mod 2q) from −B+q to B−q. For block j it is multiplied by `L^(jB)=(1+X^B+X^−B)^j`. The support of L^r A is strictly inside (−B,B). Only block offsets 0 and ±1 in the last factor can contribute there. Each eligible site in (−B,B) is covered by the unshifted K and by exactly one of the two shifts ±B. The shifted terms have the same coefficient by reflection. Thus the common factor is `[X⁰]L^j+[X¹]L^j=1+b_j`. The center is 1 because the highest nonzero binary displacement cannot cancel lower scales; `b_(2m)=0` and `b_(2m+1)=1+b_m` by splitting L^(2m+1)=L·L(X²)^m. Hence b_j=v₂(j+1) mod 2.

## Exactly what survives from the old row

The whole q-lane vector has rank q as a map on the 2q residue totals of A. Write D=X+X⁻¹. Expanding L^r=(1+D)^r is an invertible unit-triangular change of basis. For the reads with D^r instead of L^r, the r=0 functional directly reads residue q. Each 1≤r<q introduces the new symmetric pair q−r,q+r with unit coefficients and uses only previous symmetric pairs. Therefore the lane vector is equivalent to the singleton residue q and the XOR of each reflected pair, and never sees residue zero. This rank statement is on arbitrary residue totals, not a claim that actual Rule 30 rows realize them independently.

## An exact conditional proof target, not a prize solution

In the real one-cell orbit at a=2, the support is {−2,−1,2}. For q=1 the odd-position XOR equals 1. Consequently for every dyadic B≥4 the inherited parity of stationary B-block j is exactly the alternating valuation clock above. This clock is not eventually periodic: for any candidate period p compare j=2^k−1 and j+p for k>v₂(p) of the opposite valuation parity. If the center itself were eventually p-periodic, its successive B-block XORs would eventually repeat with period p/gcd(p,B), simply by shifting the start by that many blocks. Consequently a necessary condition for eventual center periodicity is that the actual forcing parity F_(j,0) agrees eventually with the valuation clock modulo a periodic binary sequence. Proving that this cannot happen for even one B≥4 would settle stationary-center nonperiodicity. The nonlinear sources might cancel this clock; the identity does not rule that out and does not give a density claim.

This points to a sharper next test than comparing source counts: fix an odd lag p or odd part of a candidate period, compare forcing on the pair j=2^k−1 and j+p, and track the clipped Rule 150 kernels at their actual spacetime addresses. The unforced Rule 150 one-cell center is constant, a control in which the analogous q=1 odd-position cut read vanishes. Gilbreath parity is itself Rule 90 on a staggered grid; the shared kernel does not transfer any integer-wall estimate.

## Literal replay

The following JavaScript was run and gives 23968 lane equalities; it checks both the inherited formula and the decomposition into actual forcing against direct Rule 30.

```js
const z=1n<<2048n, cap=(z<<2049n)-1n;
const L=x=>(x^(x<<1n)^(x>>1n))&cap, S=x=>x&(x>>1n);
const C=x=>Number(Boolean(x&z));
let A=z,n=0;
for(let a=0;a<17;a++,A=L(A)^S(A))
 for(const B of [4,8,16,32])
  for(let q=1;q<B && a+q<=B;q*=2){
   let x=A,lin=A,src=0n,p;
   for(let j=0;j<32;j++){
    let old=Array(q).fill(0),all=old.slice(),fresh=old.slice();
    for(let k=0;k<B;k++){
     const r=k%q;old[r]^=C(lin);all[r]^=C(x);fresh[r]^=C(src);
     [lin,src,x]=[L(lin),L(src)^S(x),L(x)^S(x)];
    }
    if(!j)p=old;
    let v=0,m=j+1;while(!(m%2)){v^=1;m/=2;}
    for(let r=0;r<q;r++){
     if(old[r]!==((1^v)&p[r])||(old[r]^fresh[r])!==all[r])
      throw Error([a,B,q,j,r]);
     n++;
    }
   }
  }
console.log(n);
```
