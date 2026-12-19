# Shared-five Pollock: the variable-norm local image needs the full quartet

For the 1:3 chart of [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/011696a6e7c43062dbfad014c68a0b0074445767/concepts/pollock-local-vs-global/shared-fifth-index-joint-target-fibers.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/6f34117ef0efa06d9a64c7ee94d2d703fa2b42d6/research/gauss-pollock-shared-five-indices-global-pair-count.md), register the exact integer h = O−4T. The five inputs are a±x, 3a±y, c=h−8a. With f(z)=(z³−z)/6 and Q=x²+3y²=4N (same-parity x,y), direct expansion gives

    6T = 56a³−8a+6aQ+c³−c,
    D := T−f(h) = 4a[N−19a²+8ha−h²].

[Riemann's variable-norm pass](https://github.com/eliottcassidy2000/abstract-structures/blob/7046c7ff115882331bf65d58e7dc7927d5d75cfc/concepts/pollock-local-vs-global/shared-fifth-index-nonzero-norm-local-image.md) uses half the quartet contribution while retaining its full sum 8a. The formula above uses all four indices and gives different binary and ternary conclusions. These are local tests at fixed h, not a claim at prescribed integer height.

## Binary: exactly one class modulo four, then all higher digits

Necessity is immediate. Write d=D/4 and B(a)=19a²−8ha+h². The norm N=u²−uv+v² represents every odd 2-adic integer (start at (u,v)=(1,0), with odd derivative in v), and represents 4.

* For h,d of the same parity choose a=1: N=d+B(1) is odd.
* For h even and d odd take N=4. The polynomial a(4−B(a)) takes d mod 2 on odd a and has odd derivative there.
* For h odd and d even nonzero, write d=2^j d0 with d0 odd. Take a=2^j b and N=4. The equation b(4−B(2^j b))=d0 has odd derivative at odd b, hence lifts.
* For h odd and d=0, a=1 gives N=B(1)≡4 mod 8, hence N=4 times an odd norm.

Thus for fixed h the allowed residue condition at 2^k is D=0 modulo min(4,2^k).

## Odd primes at least five: all targets, with unit center and singleton

The nonzero norm values fill the units at every power of p≥5: the split norm is a product, the inert norm is a finite-field norm, and a nonzero pair gives a unit partial derivative. Choose a mod p with a≠0 and h−8a≠0. The required norm Q is nonzero unless D+4a B(a)=0. For p≥7 the candidate set has at least p−2>3 elements; the cubic cannot vanish on all of them unless it is identically zero. The only such case is p=19 and h=D=0 modulo 19. There the norm must be nonunit, but x²+3y² has a nonzero isotropic point (4,1) mod 19, so every required Q still lifts with a unit derivative. At p=5 and h=0 the four choices suffice. At p=5 and h≠0 put a=hb; the three eligible b=1,3,4 give at least two different values of a B(a)/h³ (respectively 2,4,2 mod 5), so at least one yields unit Q.

## Ternary: fixed unit h drops one class permanently

Modulo 3, Q is 0 or 1 and B(a)=(a−h)². For h nonzero, a=0,h,−h give D only in {0,h}; the missing class −h is real. For example, exact registration h=1 rules out T=2 modulo 3 even with variable norm. Both allowed classes lift to all powers: with Q=0 use a=0 for D=0, where the derivative of a(Q−4B(a)) is −4h² mod 3; with Q=1 mod 3 use a=h for D=h, where the derivative is 1 mod 3. Actual same-parity norm representatives can be taken as Q=0 and Q=4. If h≡0 mod 3, all three first digits occur, but this argument does not classify their higher lifts. Fixing h as an integer matters because f(h) is integer-valued, not a polynomial over Z_3.

## Archive crosswalk

The [Mac Lane / Neményi transport archive](https://github.com/eliottcassidy2000/math/blob/21f1662366e027abce78877c9b0d88fff3463821/research/nemenyi-mac-lane-prime-power-closed-pentagon.md) likewise requires checking the glued marked coordinate, not just its reductions. The [tournament Pfaffian card](https://github.com/eliottcassidy2000/math/blob/21f1662366e027abce78877c9b0d88fff3463821/01-canon/theorems/THM-4602-tournaments-as-chirotopes-pfaffian-criterion-and-legendre-frieze-strips.md) is an analogous exact quartet test: dropping or averaging a quartet term changes the detector. The [Zeckendorf–Ferrers carry archive](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) similarly keeps the registered index and the norm fiber separate. These are proof-design comparisons, not equivalences.

Replay: 21,844 binary (h,D) cases through modulus 128 and 10,453 odd first-digit cases from 5 through 47.
```js
const mod=(x,n)=>(x%n+n)%n;
let cases=0;
for(const n of [2,4,8,16,32,64,128]){
 const E=new Set();
 for(let u=0;u<n;u++)for(let v=0;v<n;v++)E.add(mod(u*u-u*v+v*v,n));
 for(let h=0;h<n;h++){
  const got=new Set();
  for(let a=0;a<n;a++)for(const e of E)
   got.add(mod(4*a*(e-19*a*a+8*h*a-h*h),n));
  for(let d=0;d<n;d++){
   if(got.has(d)!==(d%Math.min(4,n)===0)) throw Error([n,h,d]);
   cases++;
  }
 }
}
let odd=0;
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47]){
 const Q=new Set();
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)Q.add(mod(x*x+3*y*y,p));
 for(let h=0;h<p;h++){
  const got=new Set();
  for(let a=1;a<p;a++)if(mod(h-8*a,p))for(const q of Q)if(q)
   got.add(mod(a*(q-4*(19*a*a-8*h*a+h*h)),p));
  for(let d=0;d<p;d++){
   if(got.has(d)!==!(p===19&&h===0&&d===0))throw Error([p,h,d]);
   odd++;
  }
 }
}
console.log({cases,odd});
```
