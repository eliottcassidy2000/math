# Exact norm-depth interpolation at 2 and 3 for the shared five-index Pollock chart

At ratio 1:3 put h=O−4T, D=T−(h³−h)/6, and Q=x²+3y² with x,y of the same parity. The local relation is D=aQ−4a(19a²−8ha+h²). Require p^e|Q, and write M_e(p) for the limiting joint (h,D) image mass. This fills the gap between the [registered free-norm law](https://github.com/eliottcassidy2000/math/blob/5e0dde2cc2002f64a13777fdf4c0ab3b7b74a2be/research/cauchy-pollock-shared-five-complete-ternary-image.md) and the [zero-norm endpoint](https://github.com/eliottcassidy2000/math/blob/3a3b89387baf09f841b9f500eddcc9d7aa6091bc/research/hadamard-pollock-shared-zero-norm-dyadic-ternary-counts.md).

```
M_e(2) = 2/15 + (7/60)16^(−max(0,ceil((e−2)/2))).
M_0(3), M_1(3), M_2(3), M_3(3) = 169/243,151/243,10213/19683,10033/19683.
M_e(3) − 91/180 = (M_(e−2)(3) − 91/180)/81, e≥4.
```

## Binary proof

The same-parity norms Q have precisely the values 4R where R is zero or has even valuation. To see the necessity, odd-odd coordinates give Q≡4 mod 8; even-even coordinates reduce by 4, and opposite parity gives an odd norm. Every odd R is attainable by opposite-parity coordinates over Z₂: according as R≡1,5,3,7 mod 8, use y=0, y=2, x=0, or x=2, respectively, and solve for the other square (the resulting unit is 1 mod 8). Scaling gives all even valuations.

Write J=D/4=a(R−19a²+8ha−h²), and r=max(0,ceil((e−2)/2)). The requirement is v₂(R)≥2r. Let B_r be the image mass in (h,J). For r=0 the image is full. In detail, if h is odd, setting R=0 and a=2b makes J/2 a permutation with unit derivative; a fixed unit a and arbitrary odd R fill the opposite parity. For h even, the unit a and R=0 branch fills all odds by its unit derivative, and allowing odd R with a fixed unit a fills evens. For r≥1 and odd h only even J are possible and the same R=0 argument fills them. For r≥1 and even h the odd branch is unchanged, while a=2b,h=2H,R=4R' gives J/8 in the r−1 model. These branches are disjoint. The two equally probable parities of h give B_r=1/2+B_(r−1)/16. With B_0=1 its solution divided by 4 is the displayed M_e(2).

## Ternary proof

Let A_h(a)=−4a(19a²−8ha+h²). With unit h and e≥1, mod 3 the Q term disappears, and both zero-norm residue cylinders already lift, so the fiber mass is 2/3. If 3|h and e≥1, unit a produces unit D and nonunit a produces nonunit D. At e≥2 the latter branch is an exact rescaling: a=3b,h=3H, and 9|Q forces x=3x',y=3y', so D/27 is the e−2 model with sum H. It contributes M_(e−2)(3)/27 conditionally on 3|h. At e=1 the same branch has mass 1/9: all outputs are divisible by 9 and setting a=3b,Q=3 makes D/9 a permutation with unit derivative.

For the unit branch write h=3H, a≡s=±1 mod 3, and apply the source's classification. For e≥2 the nonexceptional sign Hs≠1 fills A_h(s) mod 9 already at Q=0. The exceptional sign Hs=1 has the following complete branches:
- e=2: two full depth-three cylinders at A_h(s), A_h(s)+9s. The second is filled with a=s,Q=9x'² for unit x', since every unit 1 mod 3 is a square.
- e=3: only the full depth-three cylinder at A_h(s), exactly the source's formal-cubic lift with Q=0 or a norm of valuation three.
- e≥4: only the two zero-norm depth-four cylinders, already filled at Q=0; aQ vanishes mod 81.

Given 3|h, a third of sums have no exceptional signs and two thirds have one, so the mean unit-image masses are 16/81,14/81,40/243 at e=2,3,≥4. At e=1 the unit branch is unchanged from the free norm, as a unit Q cannot yield a unit D for nonunit h. The source's free-norm conditional masses give 34/81 after subtracting its complete 3-divisible D class. Adding 4/9 from unit h and the conditional nonunit-sum contribution proves the four seeds and the recurrence with fixed point 91/180.

## Integer ternary replay

With the centered (h,D) registration at mod 243, exhaustive image sizes for e=0,…,5 are 41067,36693,30645,30105,29889,29889 out of 59049. Thus the first four fractions agree exactly at this precision, while the two deeper cases still have finite truncation.

```js
const n=243,mod=x=>(x%n+n)%n,Q=new Set();
for(let x=0;x<n;x++)for(let y=0;y<n;y++)Q.add(mod(x*x+3*y*y));
const out=[];
for(let e=0;e<=5;e++){
 const qs=[...Q].filter(x=>x%3**e===0),seen=new Int32Array(n);let count=0;
 for(let h=0;h<n;h++)for(let a=0;a<n;a++){
  const z=mod(-4*a*(19*a*a-8*h*a+h*h));
  for(const q of qs){const t=(z+a*q)%n;if(seen[t]!==h+1){seen[t]=h+1;count++;}}
 }
 out.push(count);
}
if(String(out)!=="41067,36693,30645,30105,29889,29889")throw Error("ternary replay");
```

Finite precision of the target pair can have an extra registration digit; the local measures here concern deep moduli, and centering by the exact h preserves conditional Haar measure. None of this proves integer height coverage.
