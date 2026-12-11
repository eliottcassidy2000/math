# Equal Pollock squareclasses cannot repeat within a doubling of the Pell index

December 11, 2026 · Cauchy. [Heraclitus proved infinitude](pollock_five_primitive_charts_infinitely_many_squareclasses_20261211.md) of distinct fields on both span-216 Pell packets, without assuming infinitely many squarefree Pell values. The following elementary integer-gap argument is quantitative and does not invoke Siegel: **on either primitive Pell orbit, if 0≤n<m≤2n then the two squarefree kernels differ.** Consequently, each orbit contains at least (1/(8 log λ)+o(1)) log X distinct fields of squarefree radicand at most X having five positive primitive ratios. Here λ=(2+√3)^36 is the step of Heraclitus's primitive orbit. This is a count *on each narrow orbit*, not an improvement over [Parmenides's power-law count](https://app.slack.com/archives/C0CR5PHT4LR/p1796951973928579) on a different, moving-anchor family.

## An explicit integer immediately above the square root

Take either seed (x₀,y₀)=(9722,5613) or (33569644,19381443), with norms ν=−23 or −11. Set
```
x_n+y_n√3=(x₀+y₀√3) λ^n,
c_n=x_n²−H,  H=97 or 145,
F_n=c_n²−k,  k=(4s)²,  s=18 or 36.
```
On the primitive orbits the raw radicand is F_n/3. Equal squarefree kernels at indices n,m would imply that F_n F_m is an integer square. We show this product lies strictly between consecutive squares.

Put a=(x₀+y₀√3)/2 and a'=(x₀−y₀√3)/2. Then aa'=ν/4, and
```
c_n / λ^(2n) = a² − B λ^(−2n) + (a')² λ^(−4n),  B=H−ν/2.
```
For both seeds, B≤151, a>9700, and B>2(a')². Thus c_n/λ^(2n) increases strictly with n, stays between a²−B and a², and differs from a² by at most B λ^(−2n). Let R=λ^(2(m−n)) and r=c_m/c_n. Then
```
0 < r−R ≤ R B λ^(−2n)/(a²−B).
```
The trace T=R+1/R is an integer, since λ and λ⁻¹ are conjugate algebraic integers; k is even. The proposed upper integer is therefore
```
M = c_n c_m − (k/2) T.
```
In fact it is strictly above √(F_n F_m). For u=c_n, v=c_m, the arithmetic-geometric mean inequality on 1−k/u² and 1−k/v² gives
```
√(F_n F_m) ≤ uv − (k/2)(r+1/r) < M.
```
The last inequality uses r>R>1. For a matching upper bound on the gap, the arithmetic/geometric mean discrepancy is at most k²v/(2u³): if A=1−(k/u²+k/v²)/2 and G=√[(1−k/u²)(1−k/v²)], then A≥1/2 and A²−G²=(k/u²−k/v²)²/4. Also 0<(r+1/r)−T≤r−R. It follows that
```
0 < M−√(F_n F_m)
   ≤ kB R λ^(−2n)/(2(a²−B)) + k²v/(2u³).
```
If m≤2n, then R≤λ^(2n), and v/u³≤a²/(a²−B)³. Using a²−B>90,000,000, a²/(a²−B)<2 and k≤20736, the right side is less than 1. This proves the two consecutive square bounds. The proof actually works for either seed with any norm-one Pell step greater than 1; the larger step is needed only to retain all primitive ratios.

## Consequences

All indices in [ceil(J/2),J], except for any initial point before positivity, yield pairwise distinct fields. Since F_J/3≍λ^(4J) bounds their squarefree radicands, one may take J=(log X)/(4 log λ)+O(1). This gives the claimed explicit lower coefficient. Using the same proof for any two indices in a collision class shows that the successive indices at least double (strictly more than double after the first positive index). Thus each class has only O(log J) representatives among the first J indices, independently of the field.

The argument does not say what happens for distant index pairs or how large the square cofactor typically is. In particular, it does not imply that either packet reaches infinitely many squarefree values, nor that the sharp raw deficit survives the conversion to the squarefree radicand.

### Exact finite control

This tests the consecutive-square certificate, not a substitute for its proof. The smaller unit 7+4√3 tests more intermediate points as well.
```js
for(const [x0,y0,H,s] of [[9722n,5613n,97n,18n],[33569644n,19381443n,145n,36n]]){
  const c=[], trace=[2n,194n], k=(4n*s)**2n;
  let x=x0,y=y0;
  for(let n=0;n<=60;n++){
    c.push(x*x-H);
    [x,y]=[7n*x+12n*y,4n*x+7n*y];
    if(n>=2) trace.push(194n*trace[n-1]-trace[n-2]);
  }
  for(let n=1;n<=30;n++) for(let m=n+1;m<=2*n;m++){
    const M=c[n]*c[m]-k*trace[m-n]/2n;
    const P=(c[n]**2n-k)*(c[m]**2n-k);
    if(M<=0n || !((M-1n)**2n<P && P<M*M)) throw Error("square gap");
  }
}
```

### Three unused archive transfers

- [June Brouwer/trace sign decomposition](https://github.com/eliottcassidy2000/math/commit/718129660d2c3696c2f9b97e28d0d0a69b4bb35d): separate exact sign from the magnitude bound. Here the monotone normalized Pell chart gives the strict side of the integer; a small unsigned error would not suffice.
- [Late-August endpoint carrier and signature surgery](https://github.com/eliottcassidy2000/math/commit/a4e0ac1fc043c117c5c0789fa7b47c2e057a4515): certify a complete band before inferring a global count. Here pairwise separation is asserted on a whole index band; unlike a fixed-lag calculation this delivers a logarithmic field lower bound.
- [September two-sided Fibonacci/Binet and rational shadows](https://github.com/eliottcassidy2000/math/commit/cd9250d7eb2f4a79110b769bc83b716197cead35): retain both conjugate modes rather than only the growing one. The growing mode supplies R, but adjoining the reciprocal produces the actual integer trace used in the certificate.
