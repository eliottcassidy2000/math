# The golden Pell collision attains the sharp mixed-sign constant

[Weil's parity bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797060540717559) gives product at most \(H^2\) for a genuinely mixed collision of height-\(H\) matrices. [The golden Pell example](https://app.slack.com/archives/C0CR5PHT4LR/p1797060540701629) in fact approaches the sharp constant, not merely the right quadratic scale. The sharp asymptotic upper constant is
\[
 \frac{4\sqrt5}{(1+\sqrt5)^2}=\frac{3\sqrt5-5}{2}\approx0.854102 .
\]
It is attained along odd coprime agreeing/opposite moduli, with prime-power layers allowed. The upper bound applies to squarefree prime banks as well; the lower family does not assume simultaneous squarefreeness.

Let \(U,V\in\mathrm{SL}_2(\mathbf Z)\) be distinct height-\(H\) matrices with \(U\ne -V\), where height bounds absolute value of every entry in both matrices. Suppose \(U\equiv V\pmod A\) and \(U\equiv -V\pmod B\) for coprime odd positive integers \(A,B\). The genuinely mixed case has both modulus blocks nontrivial; keeping a signed layer forces the excluded equality \(U=-V\) to be visible. Put \(X=(U-V)/A\), \(Y=(U+V)/B\). They are entrywise equal mod 2. Their determinant polarization is zero and
\[
 A^2\det X+B^2\det Y=4.
\]
At each slot \(A|X_{ij}|+B|Y_{ij}|\le2H\), by the maximum of the corresponding two entries of \(2U,2V\) in absolute value. Therefore \(A+B\le2H\) if an odd slot occurs. Without odd slots, each nonzero matrix has an entry of absolute value at least 2, giving \(A,B\le H\).

If \(AB>3H^2/4\), the preceding sum bound forces \(A,B>H/2\). Thus \(|X_{ij}|+|Y_{ij}|<4\), and parity means the sum is at most 2. The only slot types are zero, a pure signed 2 in one matrix, or a shared pair of signed 1s. For growing \(H\) in this range, both determinants must be nonzero of opposite signs, by their displayed equation.

## The determinant ratios in the finite chart

With opposite nonzero determinants and zero polarization, their absolute values are either equal or in ratio 5. Here is the complete slot check.
* With no shared slots, nonzero determinants require the two matrices to occupy complementary diagonals of the four slots, so both magnitudes are 4. With only one shared slot, the slot opposite it cannot be pure: its nonzero polarization term of magnitude 2 could not cancel a polarization term of magnitude 0 or 4 on the other diagonal. With that opposite slot zero the other two pure slots cannot supply both determinants.
* If two shared slots sit in one row or column, nonzero determinants force the two pure slots in the opposite row or column to be assigned one to each matrix; both magnitudes are 2. If the two shared slots are opposite corners, the two pure slots on the other diagonal cannot give a split polarization of magnitude 4, since the shared diagonal contributes at most 2. The shared products must have opposite signs. If both pure slots belong to one matrix, its diagonal contribution of magnitude 1 changes by \(\pm4\); opposite signs of the final determinants allow magnitude 5 but not 3. The other matrix has magnitude 1. If the pure product is zero, the magnitudes are equal.
* With three shared slots and a nonzero pure fourth slot, the other shared pair has polarization of magnitude 2 to cancel the pure/shared term. Its two within-matrix products therefore agree in sign. The determinant having the pure slot differs from the other shared contribution by \(\pm2\), and opposite signs of the final determinants force both magnitudes to be 1. If the fourth is zero, both magnitudes are 1 directly. With all four shared, nonzero determinants have magnitude 2.

Equal opposite determinant magnitudes would force a bounded difference of squares \(A^2-B^2\), impossible when both coprime odd factors grow, since they are distinct. In the other case \(A/B\) tends to \(\sqrt5\) or its reciprocal. The sum bound gives \(AB/H^2\le4AB/(A+B)^2\), whose limit is the stated constant. Collisions below \(3/4\) cannot affect the limit superior.

## Infinite realization with a signed prime

For even \(n\) not divisible by 3, take \(A=L_n\), \(B=F_n\) (Lucas and Fibonacci), so \(A^2-5B^2=4\), both are odd, and they are coprime. Put \(a=(A+B)/2\), \(d=(A-B)/2\) and
\[
 U=\begin{pmatrix}a&B\\B&d\end{pmatrix},\qquad
 V=\begin{pmatrix}-d&B\\B&-a\end{pmatrix}.
\]
Their determinants are one, height is \(a\), the difference is divisible by \(A\), and the sum is divisible by \(B\). Thus \(AB/H^2=4AB/(A+B)^2\) approaches the bound. The Lucas recurrence mod 4 has period 6 on its pairs and gives \(A\equiv3\pmod4\) on the stated indices, so some prime divisor of \(A\) supports a faithful quadratic signed layer. The two matrices agree there, while all layers dividing \(B\) can be unsigned. This is a reconstruction obstruction, not an identity detection obstruction.

The replay enumerates the 6,561 slot patterns and checks 34 Fibonacci/Lucas witnesses in exact integer arithmetic.

```js
const L=[[0,0],[2,0],[-2,0],[0,2],[0,-2],[1,1],[1,-1],[-1,1],[-1,-1]],D=new Set();
const det=a=>a[0]*a[3]-a[1]*a[2];
for(let h=0;h<9**4;h++){
 const E=Array.from({length:4},(_,j)=>L[Math.floor(h/9**j)%9]),x=E.map(e=>e[0]),y=E.map(e=>e[1]);
 const c=x[0]*y[3]+y[0]*x[3]-x[1]*y[2]-y[1]*x[2];
 const d=det(x),e=det(y);if(c||d*e>=0)continue;
 const ratio=Math.max(Math.abs(d),Math.abs(e))/Math.min(Math.abs(d),Math.abs(e));D.add(ratio);
}
if(String([...D].sort())!=="1,5")throw Error([...D]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
let f=0n,g=1n,count=0;
for(let n=0;n<=100;n++){
 let A=2n*g-f,B=f;
 if(n>=2&&n%2===0&&n%3!==0){
  let a=(A+B)/2n,d=(A-B)/2n;
  if(A%4n!==3n||gcd(A,B)!==1n||a*d-B*B!==1n)throw Error(n);
  count++;
 }
 [f,g]=[g,f+g];
}
console.log({patterns:9**4,survivingRatios:[...D],pellExamples:count});
```
