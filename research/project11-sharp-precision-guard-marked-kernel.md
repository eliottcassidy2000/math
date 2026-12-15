# Rank jumps can be repaired with an exact, output-dependent precision guard

This extends the [post-factor kernel lift](https://github.com/eliottcassidy2000/math/blob/023e390d27c9fcdcf0ac384ed78ae1420624ad30/research/project11-post-factor-short-common-kernel-lift.md), which assumes constant rank at the selected primes, and the [saturated-image defect sequence](https://github.com/eliottcassidy2000/math/blob/b9de2253b5eff94bf649ce572af4a1d851cc02d5/research/ulam-height-gaussian-equality-and-marked-reduction-defect.md). Work with one fixed integral presentation A and a fixed marked output L, both integer matrices. The result applies even when the rank of A drops modulo p.

## Local guard, sharp at every output precision

Write O=Z_p, K=ker(A:O^n→O^m), B=L(K), and C=O^s/B. In local Smith coordinates let f_i be the constrained domain columns and p^{e_i} their nonzero invariant factors (units absorbed in the chosen row basis). Put c_i=[Lf_i] in C and v_i=sup{v≥0:c_i∈p^v C}, with v_i=∞ for c_i=0. We seek the least t for which every solution of A x=0 mod p^{h+t} yields a genuine marked output mod p^h. This is an equality of images, not an equality of kernels. Indeed the image of the deeper kernel reduced mod p^h is the true image plus the sum of the images of p^{max(h+t−e_i,0)} L f_i. In C each of these must vanish mod p^h. In a Smith presentation of C, use cyclic summands O/p^b and free summands with b=∞. A nonzero coordinate of c_i of valuation v<b needs exponent a with a+v≥min(b,h). If v≥h this is automatic. If v<h and b≥h this requires t≥e_i−v. If v<h and b<h it requires only t≥e_i−v−(h−b). At a fixed h the exact formula therefore uses all the coordinate valuations:
```
t(h) = max({0} ∪ { e_i − v − max(0,h−b) : nonzero coordinates with v < min(h,b) }).
```
In particular the least uniform guard is t_p=max(0,max_i(e_i−v_i)): whenever v_i<e_i is the worst offender, choose any coordinate attaining v_i and set h=v_i+1≤b. Then the term e_i−v_i is necessary. For the identity output, C is free with all constrained columns primitive, so this is just max e_i. For a partial output the guard may be much smaller even if A loses rank. The formulas are intrinsic as minimal precision, although computed in Smith coordinates.

## Simultaneous repair and height

For each prime p in a finite window, suppose the named output at mod p^{h_p} comes from a solution checked to h_p+t_p. It then belongs to B mod p^{h_p}; choose preimages in the p-adic kernel. A fixed integral basis of ker_Z A is a basis of each p-adic kernel by integral Smith form. Apply CRT **on its coefficient vector** to obtain one actual integer kernel vector matching every named output. Each coefficient can be taken of size at most half the product of the requested moduli (the larger checked depths are not part of this CRT cost). If s_r is the largest nonzero integral Smith factor of A then t_p≤v_p(s_r), hence the product of all guard prime powers divides s_r. This pays the entire extra precision from one actual integer even when ranks jump.

If F_old, G, and the factor-specific membership witnesses are all needed, include them together in the output L. If only G will be used, the smaller guard for its projection is sufficient, but then no claim is made about recovering the witness coefficients mod p^{h_p}. A stationary frame can read the relevant ranks after replay; it cannot replace the marked output calculation.

In Project 11 the linear equalizer is formed *after* the factors are fixed by nullFiltration; the guard theorem does not identify a common integral monomial menu for those cuts. It replaces the constant-rank hypothesis **once that menu exists**, and makes the needed input a finite congruence depth rather than rank stability.

## Replay

The exact arithmetic replay below compares the uniform formula with the gcd of all deeper-approximate marked outputs on 151,632 small presentations with two constrained columns and one free column. It is not a Lean build.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const vp=(m,p)=>{if(!m)return Infinity;let v=0;while(m%p===0){v++;m/=p;}return v;};
let checked=0;
for(const p of [2,3,5])for(let b=0;b<=5;b++)for(let e=0;e<=5;e++)for(let f=0;f<=5;f++)
for(let w=0;w<18;w++)for(let z=0;z<13;z++){
 let d=w%p**b?w:0, c=z%p**b?z:0;
 let pred=Math.max(0,e-vp(d,p),f-vp(c,p)),found;
 for(let t=0;t<=5;t++){
  let ok=true;
  for(let h=1;h<=6;h++){
   const n=p**h,B=p**b;
   let g=gcd(n,B);
   const u=gcd(g,w*p**Math.max(h+t-e,0));
   const q=gcd(u,z*p**Math.max(h+t-f,0));
   if(q!==g)ok=false;
  }
  if(ok){found=t;break;}
 }
 if(pred!==found)throw Error([p,b,e,f,w,z,pred,found]);
 checked++;
}console.log(checked);
```
