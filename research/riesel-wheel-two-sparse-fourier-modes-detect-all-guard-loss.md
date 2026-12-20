# Two sparse Fourier modes see every lost Riesel guard

In the [period-24 Riesel phase archive](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md), let the signed slack at exponent e be the number of present guards at e minus one. The two normalized covers A,B and their translations have nonnegative slack. [Gauss's seven-mode moment example](https://github.com/eliottcassidy2000/math/blob/39069f92aa32c3dea310cec7fe2a60faa5058ece/research/gauss-riesel-wheel-seven-positive-frobenius-moment-controls.md) shows that removal of 241 is invisible to the first seven consecutive characters.

However, **the two-mode bank {0,8} detects every nonempty subset of deleted guards**, in either normalized cover and every translated phase. Two is the minimum possible cardinality, and every minimum bank is a translation of {0,8} or {0,16} in frequency space. So consecutive bandwidth and number of modes are different resources. The sparse pair reaches frequency 8; it is not a claim about a test with highest frequency at most 6.

## The order-three shadow

Put ω=exp(2πi/3); the two modes read the mass M and the order-three Fourier coefficient C. If c=(c_0,c_1,c_2) is the folded signed slack modulo 3, then
[
M=c_0+c_1+c_2,\quad C=c_0+c_1ω+c_2ω^2,\quad
\det\begin{pmatrix}M&C\\\overline C&M\end{pmatrix}
=3(c_0c_1+c_1c_2+c_2c_0).
]
The entire single-removal catalog for A is:
```
lost p    mod-3 slack       determinant
3         (3,-3,-4)          -27
5         (5,-1,-2)          -39
7         (-1,1,0)            -3
13        (7,-1,0)           -21
17        (6,0,-1)           -18
241       (7,1,-1)            -3
```
B exchanges the final two fold coordinates, and translations cyclically permute them, leaving the determinant unchanged. Deleting more guards subtracts positive semidefinite Gram terms, so the same negative direction for any one deleted guard remains negative. Conversely the complete wheel has nonnegative slack, hence positive semidefinite moment Gram at every frequency set.

## Why the pair is unique

For A with 241 lost, the signed Fourier coefficient at frequency k is
[
8[8\mid k]-ζ^{15k}+ζ^{19k}-ζ^{23k},\qquad ζ=\exp(2πi/24).
]
If k is not divisible by 8, its norm is at most 3 by the triangle inequality and the two equal diagonal entries are 7; this cannot detect the hole. The sole nonzero multiples of 8 are 8,16, with coefficient 7±i√3 and determinant 49−52=−3. This proves uniqueness modulo translation of both selected frequencies and sign. For the 241 deletion no single frequency can distinguish nonnegative slack from a hole, since the total mass is 7.

One explicit sparse negative polynomial for normalized A is
[
F(z)=4+(-4+i)z^8.
]
Its signed squared norm is exactly 7−8√3<0. Seven positive slots are multiples of three, each contributing one; the remaining positive slot and the hole differ by −8√3. Under reflection conjugate the polynomial, and under phase translation multiply its second coefficient by the appropriate phase.

## Replay and relation to the larger research

```js
const P=[3,5,7,13,17,241],D=[2,4,3,12,8,24],
 A=[0,1,0,7,3,23],B=[0,1,0,11,3,7];
for(const base of [A,B])for(let t=0;t<24;t++){
 let det=[];
 for(let j=0;j<P.length;j++){
  let c=[0,0,0];
  for(let e=0;e<24;e++)c[e%3]+=D.reduce((a,d,i)=>a+Number(i!==j&&e%d===(base[i]+t)%d),-1);
  det.push(3*(c[0]*c[1]+c[1]*c[2]+c[2]*c[0]));
 }
 if(String(det)!=="-27,-39,-3,-21,-18,-3")throw Error("fold");
}
```

This is an exact transfer among (i) the 24=3·8 CRT axes, (ii) the rooted-Gilbreath idea that an adaptive repair must locate one named defect rather than recover an entire state, and (iii) the [four-tower/exception-bank result](https://github.com/eliottcassidy2000/math/blob/68d93d7f60b9085eee3c0f84e54288273c4ba8f5/research/riesel-obstinate-24-wheel-exception-bank-tower-holes.md). In the finite subfamily model the positivity test needs the correct harmonic, not a long initial stretch. The [elliptic RH manuscript](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf) still requires its global arithmetic degree inequality; this finite low-rank spectral criterion is a concrete stress test, not a replacement.
