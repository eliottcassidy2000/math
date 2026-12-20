# An empirical affine formula for the fourth Paley trace modulo 32

A further sharpening of the [one-XOR census](https://github.com/eliottcassidy2000/math/blob/a33f3ae61b7efb51597a5f195fc1259f6f476e49/research/riemann-paley-face-parity-one-extra-bit.md): for every prime 79<=p<=1019 with p=3 mod 4, and every normalized frame (0,1,b,d), the quartic trace z satisfies

    z = p+1 + A_(p mod 8)[k] + sum_i c_i[k] f_i   (mod 32),

where f_i are the four monic cubic face traces in lexicographic triple order and k is the five-bit positive-arc mask for (0,b),(0,d),(1,b),(1,d),(b,d), in increasing bit order. The sixth arc 0→1 is fixed. The coefficient c_i[k] is 1+2*((C[k] >> (2*i)) & 3); the digits in this choice are 0 or 1, so the coefficients are 1 or 3. All tables are independent of p. This is a tested identity, not a theorem over arbitrary fields.

```
C  = [20,80,16,17,84,68,80,5,65,5,20,21,20,4,65,20,17,16,80,20,68,17,5,21,81,80,65,5,17,68,1,17]
A3 = [0,0,8,0,24,0,0,0,0,0,0,24,0,8,0,0,0,8,0,0,0,0,0,24,24,0,0,0,0,0,8,0]
A7 = [0,0,0,0,16,0,16,0,16,16,16,16,16,0,16,0,0,0,0,0,16,16,16,16,16,16,0,0,16,16,0,0]
```

To replay, use the T-table, k0, f, z definitions from the prior census, loop primes from 79 through 1019 in the 3-mod-4 progression, and replace the XOR fit with:

```js
const A = p%8===3 ? A3 : A7;
const rhs=f.reduce((v,a,i)=>v+a*(1+2*((C[k0]>>(2*i))&3)), p+1+A[k0]);
if ((z-rhs)&31) throw Error("affine congruence failed");
```

The coefficients were first obtained by fitting odd residues modulo eight to trace/4 at p=79, separately for each arc mask. Choosing the smallest packed fitting coefficients yielded the displayed table. The intercept was then checked at every frame and depended only on p modulo 32; subtracting p+1 reduced the eight intercept tables to two. The additional primes were not used to change the coefficient table. The general proof and the extension to prime powers remain open.
