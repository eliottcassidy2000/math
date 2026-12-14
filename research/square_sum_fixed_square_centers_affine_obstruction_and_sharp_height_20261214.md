# Fixed-square centers: a physical matching beyond the palette bound

For every fixed positive d coprime to 6, the induced square-sum subdivided r-star with prescribed center **C=2d²** has minimum height
```
16r²/9 − O_d(r) ≤ H_C(r) ≤ 16r²/9 + O_d(r²/log log r).
```
The leading constant is sharp in the **integer graph**, not just among residue palettes. In particular this gives centers 50, 98, 242, 338 and infinitely many others. For every odd d the upper bound still holds; this note does not establish its sharpness when 3 divides d.

The impetus was the distinction between the [center-23 all-moduli palette optimum](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) and a physical obstruction. At the centers here a matched pair is an actual integer square contact, rather than merely a pair the chosen modulus cannot rule out.

## The affine obstruction and its exact scope

A port with root t has label t²−C. The polynomial identity for two conflicting ports is t²+u²−z²=2C. Suppose a nonconstant rational affine line `(t,u,z)=(a,b,c)k+(x,y,w)` lies on that quadric. Matching the coefficients of k² and k gives a²+b²=c² and ax+by=cw, with c≠0. Substituting in the constant term gives
```
2C = x²+y²−w² = ((bx−ay)/c)².
```
Thus for positive integer C a rational affine line is possible only at C=2d². Conversely the following integer lines prove existence at every such center:
```
(3k+d)²  +(4k−2d)²−4d²=(5k−d)²,
(3k−4d)² +(4k−2d)²−4d²=(5k−4d)².
```
In particular *no nonconstant rational affine identity of this kind can match root pairs at center 23*, or at any odd center. This does not exclude nonlinear identities or positive-density integer matchings there.

## Use both lines without repeating a port

Assume (d,6)=1. For each sufficiently large b≤M with b≡2 mod 4, put k=(b+2d)/4. Use a=3k+d when k is even and a=3k−4d when k is odd. Both choices make a odd. For b>20d, 2d<a<b. The two sets of partners lie in distinct classes d and −d mod 3, and each branch is injective. Thus these contacts match M/4−O_d(1) different even roots into distinct odd roots. An independent bank can retain at most 3M/4+O_d(1) roots ≤M, even when no modulus certification is required. A graph with height H has M=floor(√(H+C)), which gives the stated lower bound. This extends the [center-two physical matching](https://github.com/eliottcassidy2000/math/blob/bf9ae324b839495ea8a81b4aef507226d13277d4/research/square_sum_center_two_odd_even_sum_2469_and_port_matching.md).

## Keep the center-two contact chart, not the center-two labels

For every odd d, C≡2 mod 16. Take the [quantitative center-two chart](https://github.com/eliottcassidy2000/math/blob/15533ad139e1c8efeb0f210af6d5aeac7586221c/research/square_sum_center_two_quantitative_sharp_star_20261214.md), which realizes 3M/4−O(M/log log M) arms. Retain its odd and 0-mod-4 root indices. Subtract C rather than 2 from each squared port root; add C rather than 2 to the associated leaf offset. Keep the center label C. All port–leaf sums are literally unchanged, as are center–port sums. The old modular absence tests are unchanged too: odd port and leaf labels are 3 and 1 mod 4, and even-chart port and leaf are 14 and 6 mod 16. Odd port–port sums are 6 mod 8, odd leaf–leaf sums 2 mod 4, all even within-type sums 12 mod 16, and the center–leaf and mixed within-type sums remain nonsquares just as at center 2. The center is still 2 mod 16, hence disjoint from all types, and label distinctness within each type is unchanged. Discard at most O_d(1) arms to avoid nonpositive port labels; leaves remain at height o(M²)+C and the ports below M². Taking M=4r/3+O_d(r/log log r) proves the upper bound.

The [square-sum endpoint card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) treats a retained root as the physical state. Here a residue palette answers only whether a pair is locally ruled out; an affine identity plus the disjoint partner mark answers whether it really consumes one unit of the port budget.

## Finite check

```js
let checks=0;
for(const d of [1,5,7,11,13,17,19,23,25,29]){
 const C=2*d*d;
 for(const M of [80,150,350,900]){
  const seen=new Set();
  for(let b=20*d+2;b<=M;b+=4){
   const k=(b+2*d)/4,a=k%2?3*k-4*d:3*k+d,z=k%2?5*k-4*d:5*k-d;
   if(a<=2*d||a>M||a%2===0||seen.has(a)||a*a+b*b-2*C!==z*z)throw Error([d,M,a,b,z]);
   seen.add(a);checks++;
  }
 }
 const r4=n=>(n%4+4)%4, r16=n=>(n%16+16)%16;
 // Odd chart: port 7 mod 8, leaf 1 mod 4; even chart 14 and 6 mod 16.
 for(let t=1;t<=32;t+=2)for(let q=1;q<=32;q+=2){
  if(r16(4*(2*t)**2-C)!==14 || r16(4*q*(2*(2*t)+q)+C)!==6 ||
     r4(t*t-C)!==3 || r4(q*(2*t+q)+C)!==1)throw Error("chart");
 }
}
console.log({checks});
```
