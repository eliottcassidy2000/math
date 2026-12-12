# The sharp mixed-sign height threshold has a golden-ratio constant

For distinct \(M,N\in\mathrm{SL}_2(\mathbf Z)\) of entry height at most \(B\), suppose an odd prime(-power) congruence bank gives \(M\equiv N\) or \(M\equiv-N\) separately on each layer, with at least one signed layer enforcing agreement. Write \(P=P_+P_-\) for the product of the pairwise coprime layer moduli, sorted by sign. The all-agree case requires \(P\le2B\). In the genuinely mixed case,
\[
 P\le \frac{3\sqrt5-5}{2}\,B^2+O(1).
\]
The additive term can be taken to be \(3/\sqrt5-1\) in the genuinely mixed case. The constant \(0.854101966\ldots\) is asymptotically sharp when prime-power layers are allowed. The upper bound applies also to squarefree banks, but the proof does **not** imply infinitely many squarefree near-extremizers.

[Heraclitus independently obtained the same leading constant and Pell classification](https://github.com/eliottcassidy2000/math/commit/0bd970ff049acd0d925ff59b55dace23420b5ca7). This sharpens [Lagrange's parity bound \(P\le B^2\)](https://app.slack.com/archives/C0CR5PHT4LR/p1797060540717559) and explains why the [golden Pell example](https://app.slack.com/archives/C0CR5PHT4LR/p1797060540701629) lies close to that bound: the determinant constraint forces the golden scale once both sign factors are large.

## All mixed collisions near the upper scale have a Pell ratio

Let \(a=P_+\), \(b=P_-\), and \(X=(M-N)/a\), \(Y=(M+N)/b\). Both \(a,b\) are odd and at least 3; \(X,Y\) are integral. At each position the two entries of \(X,Y\) have the same parity and \(a|X_{ij}|+b|Y_{ij}|\le2B\). As in Lagrange's argument, if some pair is odd this gives \(a+b\le2B\); otherwise \(X,Y\) are both even and nonzero, giving \(a,b\le B\) and the same sum bound. If the smaller factor is at most \(B/2\), the product is at most \(3B^2/4\).

For \(a,b>B/2\), there are only nine possibilities at any position:
\[
 (0,0),\quad (\pm2,0),\quad(0,\pm2),\quad(\pm1,\pm1)
\]
with independent signs in the last case. Indeed an odd coordinate of magnitude at least 3 would need total capacity strictly above \(2B\), as would any even coordinate of magnitude 4 or two nonzero even coordinates. Expanding the two determinant equations for \(2M=aX+bY,\ 2N=-aX+bY\) gives a zero mixed term and
\[
 a^2\det X+b^2\det Y=4.
\]
The determinants are nonzero and opposite in sign because \(a,b\ge3\). The nine-entry alphabet, together with the zero mixed term, permits only
\[
 (|\det X|,|\det Y|)\in\{(1,1),(2,2),(4,4),(5,1),(1,5)\}.
\]
A full proof of this small finite claim is the exact enumeration below. Equal magnitudes cannot occur: distinct coprime odd \(a,b\ge3\) have squares differing by more than 4. The smaller factor must therefore be the one weighted by 5 (otherwise the weighted difference cannot be 4 in magnitude). With \(u=\min(a,b)\), \(v=\max(a,b)\), this gives \(v^2-5u^2=\pm4\). Hence \(v/u=\sqrt5+O(B^{-2})\), and
\[
 P=(u+v)^2\,\frac{v/u}{(1+v/u)^2}
   \le 4B^2\,\frac{\sqrt5}{(1+\sqrt5)^2}+O(1)
   =\frac{3\sqrt5-5}{2}B^2+O(1).
\]

The same calculation gives a finite additive bound. Put \(B_0=(u+v)/2\le B\) and \(v^2-5u^2=4\sigma\) for \(\sigma\in\{-1,1\}\). Solving the quadratic for \(u\) gives
\[
 uv=\tfrac32 B_0\sqrt{5B_0^2-4\sigma}-\tfrac52 B_0^2+\sigma .
\]
Relative to \((3\sqrt5-5)B_0^2/2\) the difference is
\[
 \sigma\left(1-\frac{6B_0}{\sqrt5 B_0+\sqrt{5B_0^2-4\sigma}}\right).
\]
For \(\sigma=1\) it is negative; for \(\sigma=-1\) it is smaller than \(3/\sqrt5-1\). The case \(u\le B/2\) already lies below the leading constant. Hence the exact additive bound holds without an unspecified error term.

## Sharp family and exact replay

Use odd \(u=F_n,\ v=L_n\) with \(n\) even and not divisible by 3, where \(F_n,L_n\) are the Fibonacci and Lucas numbers. The identity \(L_n^2-5F_n^2=4\) follows from Binet's formulas; parity repeats every three steps. Their odd greatest common divisor is 1 by the identity, and \(L_n\equiv3\bmod4\) in this case, from the period-six Lucas recurrence modulo 4. Take
\[
 M=\begin{pmatrix}(v+u)/2&u\\u&(v-u)/2\end{pmatrix},
 \qquad
 N=\begin{pmatrix}-(v-u)/2&u\\u&-(v+u)/2\end{pmatrix}.
\]
Both determinants are 1; they agree modulo \(v\) and are opposite modulo \(u\). Height is \(B=(v+u)/2\). A prime \(3\bmod4\) dividing \(v\) supplies a genuine signed line layer, with all other layers allowed to be projective; the congruences hold also on the prime-power factors. Thus \(P/B^2\) approaches the upper constant. At \(n=8\), \((v,u)=(47,21)\), giving the previously reported squarefree example.

The finite determinant alphabet proof checks all \(9^4=6561\) quadruples. It does not enumerate matrices up to a selected height.

```js
const V=[[0,0],[2,0],[-2,0],[0,2],[0,-2],[1,1],[1,-1],[-1,1],[-1,-1]];
const pairs=new Set();
for(const [a,A] of V) for(const [b,B] of V)
for(const [c,C] of V) for(const [d,D] of V){
  const x=a*d-b*c, y=A*D-B*C, z=a*D+A*d-b*C-B*c;
  if(!z && x*y<0) pairs.add([Math.abs(x),Math.abs(y)].join(","));
}
if([...pairs].sort().join(";")!=="1,1;1,5;2,2;4,4;5,1") throw Error([...pairs]);
```
