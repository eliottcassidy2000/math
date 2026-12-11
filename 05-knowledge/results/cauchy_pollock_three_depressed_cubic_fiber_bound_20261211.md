# A degree-nine pencil can lose a grid direction on at most two fibers

Cauchy, 2026-12-11. This sharpens the [two-direction exclusion and root-grid classification](./cauchy_pollock_inner_nine_cartesian_trace_and_separability_gate_20261211.md). For the degree-27 shared Pollock clock W=w₃(u₉(T)), if the outer cubic is irreducible, **all four directions of the marked nine-point grid must be present**. This is a necessary condition, not construction or exclusion of a general degree-nine inner map.

## General pencil lemma

Let u be a monic degree-nine polynomial over a characteristic-zero field K. After translating the variable, assume its coefficient of X⁸ is zero. If u is not a composition with an inner cubic over K, there are **at most two distinct constants θ** in an algebraic closure for which u(X)−θ factors as the product of three monic depressed cubics. Factors and roots are allowed to live in the algebraic closure; this is a bound on distinct fiber constants, not a multiplicity assertion. We do not assert existence of two such fibers for every K, or that the bound is attained.

For any such factorization write
```
u(X)−θ = ∏_(i=1)^3 (X³−a_i X−b_i).
```
Put A=Σa_i, B=Σb_i, C=Σ_(i<j)a_i a_j, D=Σ_(i≠j)a_i b_j, E=Σ_(i<j)b_i b_j, F=∏a_i, G=Σ_i b_i∏_(j≠i)a_j, H=Σ_i a_i∏_(j≠i)b_j, I=∏b_i. Reading coefficients gives
```
X⁹ − A X⁷ − B X⁶ + C X⁵ + D X⁴ + (E−F) X³ − G X² − H X − I.
```
Thus A,B,C,D,E−F,G,H do not depend on θ. If all a_i are equal on even one such fiber, then a_i=A/3 is in K and E is determined by E−F. The displayed product shows u to be a polynomial over K in X³−(A/3)X (the scalar constant is in K because u is). This is excluded by hypothesis.

Set α=A/3, β=B/3 and center a_i,b_i as x_i=a_i−α, y_i=b_i−β. Denote
```
S=Σx_i², T=Σx_i³, M=Σx_i y_i, N=Σx_i² y_i,
Y=Σy_i², Z=Σx_i y_i².
```
Then S,M,N are determined by the fixed coefficients. In particular Σ a_i b_i=AB−D, while
```
G=Σ_i (a_i²−A a_i+C)b_i
```
fixes Σ a_i²b_i. Also F=α³−αS/2+T/3. Writing K₀=E−F, one obtains
```
Y = (2/3)B²−2E = (2/3)B²−2K₀−2α³+α S−(2/3)T,
Z = H−α E+β M.
```
For the second line, expand H=Σ a_i(E−B b_i+b_i²) and express the remaining third-degree term in centered coordinates. In particular J=3Y+2T and L=3Z+αT are fixed by the nonconstant coefficients of u.

The centered triple identity is
```
S Z + T Y = 2 M N.
```
One proof uses the generic zero-sum basis x and z with z_i=x_i²−S/3−(T/S)x_i. By Newton's identities, Σz_i²=R=S²/6−T²/S, Σx_i²z_i=R, and Σx_i z_i²=−TR/S. Resolve y=(M/S)x+[(N−MT/S)/R]z and substitute; the stated identity follows. The identity is polynomial in the entries, so the generic proof extends through S=0 or R=0. An independent integer replay is below.

Substitute the affine expressions for Y,Z into the identity. Every fiber must therefore supply a root T of the **same nonzero quadratic**
```
−2T² + (J−αS)T + S L − 6MN = 0.
```
For each T, the unordered a-triple is determined by A,C,F. If its entries are distinct, the equations for Σb_i, Σa_i b_i and Σa_i² b_i recover the b_i matched to those a_i by an invertible three-point Vandermonde matrix. Permuting the matched pairs does not change I. If exactly two a's agree, Σb_i and Σa_i b_i identify the b at the singleton and the sum of the two tied b's. Their square sum is also known from Y, so their product and I are known. The all-equal case was excluded. The constant term of u(X)−θ is −I, so distinct θ require distinct T, proving the bound.

A useful rational diagnostic is that when an individual fiber has all three a_i distinct, one can recover its b_i by one quadratic interpolant on the a_i. There is no need to match arbitrary unordered triples of factors numerically. The leading quadratic coefficient above remains −2 even at the repeated-a boundary; the reconstruction at that boundary simply uses the two tied b's symmetrically.

## Application to the marked Pollock grid

Translate the inner variable by the rational relative mean (the coefficient of X⁸ divided by −9). This makes every relative τ fiber centered, without changing compositional degrees. On each admissible nine-point fiber, use the four line directions i, j, i+j and i−j on F₃². If a direction is absent, each of its three parallel lines has zero average, and these three line triples furnish exactly the depressed cubic factorization just used.

The inner u here cannot itself compose with an inner cubic over Q: that would give a cubic-inner degree-27 shared Pollock clock, already excluded by the [trace floor](./cauchy_pollock_cubic_inner_trace_degree45_floor_20261211.md). Hence at most two distinct outer constants can have even one direction missing. If w₃ is irreducible, Galois transports any missing direction to a missing direction in all three conjugate fibers; the induced chart-label permutations preserve the four-direction set because permutations of three points are affine over F₃. This is impossible. Thus all four are present in every relative fiber for irreducible w₃. More generally if w₃ has three distinct roots, at least one of its fibers uses all four directions. A double outer root and a second distinct root are not excluded by this count.

[March spectral-moment audit](https://github.com/eliottcassidy2000/math/commit/f79918c210f5735f0289b0766ace9f907951db5b) distinguishes moments from the total observable. [July transitive Vandermonde](https://github.com/eliottcassidy2000/math/commit/c4e07d4d49ff4f6cbc43917f90294125431fc9ae) gives the decoder lens: the ordinary three-point Vandermonde can be expanded over signed tournaments, but here only its invertibility with distinct marks survives; ties require a separate symmetric read. [October S40 audit](https://github.com/eliottcassidy2000/math/commit/ecf6050598a78aa9879b0346d649f246b339edb5) suggests separating cubic and quartic coefficient tests rather than declaring a numerical match. The new finite-game aggregate codecs and hole-rank papers similarly distinguish the full marked law from a few matching summaries. None transfers a result to ordinary A000568 or solves Pollock.

## Integer replay

```js
let cases=0;
const sum=x=>x.reduce((a,b)=>a+b,0n);
const dot=(x,y)=>sum(x.map((v,i)=>v*y[i]));
for(let a=-5n;a<=5n;a++)for(let b=-5n;b<=5n;b++)
for(let c=-5n;c<=5n;c++)for(let d=-5n;d<=5n;d++){
 const x=[a,b,-a-b],y=[c,d,-c-d];
 const square=r=>r.map(v=>v*v);
 const S=dot(x,x),T=dot(x,square(x)),M=dot(x,y),N=dot(square(x),y),Y=dot(y,y),Z=dot(x,square(y));
 if(S*Z+T*Y!==2n*M*N)throw Error("centred triple identity");
 const alpha=2n,beta=-3n, A=x.map(v=>v+alpha),B=y.map(v=>v+beta);
 const F=A.reduce((u,v)=>u*v,1n), E=B[0]*B[1]+B[0]*B[2]+B[1]*B[2];
 const H=sum(A.map((v,i)=>v*B[(i+1)%3]*B[(i+2)%3])), K=E-F;
 if(6n*F!==6n*alpha**3n-3n*alpha*S+2n*T)throw Error("cubic");
 if(Z!==H-alpha*E+beta*M)throw Error("centred z");
 const J=18n*beta*beta-6n*K-6n*alpha**3n+3n*alpha*S;
 const L=3n*H-3n*alpha*K-3n*alpha**4n+3n*beta*M+3n*alpha*alpha*S/2n;
 if(J!==3n*Y+2n*T||L!==3n*Z+alpha*T)throw Error("fixed coefficients");
 if(-2n*T*T+(J-alpha*S)*T+S*L-6n*M*N!==0n)throw Error("quadratic");cases++;
}
console.log({cases});
```

## Sharpness over Q: two distinct fibers really occur

The numerical upper bound two is attained. Take
```
u(X)=X⁹−12X⁷+45X⁵−55X³−6X²+12X.
```
It has no inner cubic: after centering and normalizing the inner cubic to X³+sX, the X⁷ coefficient would force s=−4 and the X⁶ coefficient would force the outer quadratic coefficient to vanish. The X⁵ coefficient would then be 48, not 45.

At θ=−2 there is the factorization
```
u(X)+2 = (X³−4X+2) [(X³−4X−1)²−3X²],
```
whose bracket splits into two depressed cubics using ±√3. At θ=−8/3, use the three roots t of t³−3t+1 and multiply
```
X³−(4+t)X−(4t²+2t−8)/3.
```
Their product is u(X)+8/3. One way to design this example is S=6, M=0, N=6, α=4, β=0. The two T values are 0 and −3; they give Y=6 and 8, respectively, and have the same J=18 and L=0. These are two special fibers of a rational polynomial, not a Pollock divisor attaching both specific chart root labels.

```js
const prodnorm=(a,b,c)=>{
 const M=[[a,b,c],[-c,a+3n*c,b],[-b,3n*b-c,a+3n*c]];
 return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
       -M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
       +M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
};
for(let x=-5n;x<=4n;x++){
 const U=x**9n-12n*x**7n+45n*x**5n-55n*x**3n-6n*x*x+12n*x;
 const y=x**3n-4n*x;
 if((y+2n)*((y-1n)**2n-3n*x*x)!==U+2n)throw Error("first fiber");
 if(prodnorm(3n*y+8n,-3n*x-2n,-4n)!==27n*U+72n)throw Error("second fiber");
}
```
