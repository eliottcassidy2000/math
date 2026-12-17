# One global reflection explains the reciprocal Collatz Pell phase vetoes

The two marked square-drop/rival-sum rays of norm (-23) are not independent. **After the marking offsets, their signed bi-infinite orbits are exactly reflected by h ↔ −1−h, with the drop root d unchanged.** Consequently for any modulus their extra raw-chord *values*, not just square flags, are mirror images. This gives a direct explanation of the shared sharp cutoff found in [the four-prime sieve](https://github.com/eliottcassidy2000/math/blob/33455d9c53ec328112ce1f9786987ba6f3d89478/research/collatz-marked-pell-sharp-square-cutoffs-71-and-89.md).

## Proof

Put (arepsilon=530+69sqrt{59}), (U=arepsilon^6), and start from the two [reduced representatives](https://github.com/eliottcassidy2000/math/blob/1237d90748f2fe01099ce0d64a4ed156737fc8e5/research/collatz-square-drop-rival-sum-exact-two-rays-reverse-phase-veto.md) (A=6+sqrt{59}) and (B=891+116sqrt{59}). Both have norm −23. Direct multiplication gives
`AB = 12190 + 1587 sqrt(59) = 23 epsilon`.
The marked starts are (a=Aarepsilon^2) and (b=Barepsilon^3), so (ab=23U). Since (aar a=-23) and (ar U=U^{-1}),
`b U^h = -conj(a U^(-1-h))`
as an identity in (mathbb Z[sqrt{59}]) for every integer h. In coordinates ((w_h,d_h)), this negates w and leaves d unchanged. The extra chord (C=(290d^2-65)/81) therefore satisfies (C_B(h)=C_A(-1-h)) exactly. This also handles the division by 81 with no separate digit comparison. For any finite residue bank the action of U is invertible and periodic on both starts after lifting precision as needed, so a negative exponent that passes the bank can be replaced by arbitrarily large positive exponents in its phase.

## Application and what does not follow

- The {3,11,41,89} square flags on the two rays have periods dividing 15. Their comparison map is consequently (hmapsto14-hmod15). The first ray's joint phase 13 for the first three probes maps to phase 1 on the second. Mod 89 misses it by the same reflection, not because of a second independently tuned obstruction.
- The reflection center is **−1, not a literal 14 at all moduli**. For example, the value clock modulo 71 has period 6, so the center there is 5, not 2. This is a good hostile test against inferring global conjugacy from the 15-phase table alone.
- It relates the named rays in a signed bi-infinite extension, not as equal positive Collatz trajectories. It does not identify these rays with the separate raw-chord square-drop rays or rule out longer inverse words.

```js
const D=59n,eps=[530n,69n];
const mul=([a,b],[c,d])=>[a*c+D*b*d,a*d+b*c];
const power=(x,h)=>{let a=[1n,0n];if(h<0){x=[x[0],-x[1]];h=-h}
 for(let i=0;i<h;i++)a=mul(a,x);return a;};
const signConj=([a,b])=>[-a,b],eq=(a,b)=>{if(String(a)!==String(b))throw Error("reflection")};
const A=[6n,1n],B=[891n,116n],U=power(eps,6),a=mul(A,power(eps,2)),b=mul(B,power(eps,3));
eq(mul(A,B),eps.map(x=>23n*x));
eq(mul(a,b),U.map(x=>23n*x));
for(let h=-16;h<=16;h++)eq(mul(b,power(U,h)),signConj(mul(a,power(U,-1-h))));
```
