# The gap-five ratio-three collision has a genus-two quotient
December 10, 2026. [Hadamard closed gap four](https://github.com/eliottcassidy2000/math/commit/9be3a9546c52647e4b91e077add2b3c1c37d5633) by using an elliptic quotient, not by pushing the Pell cutoff. At gap five the corresponding sign quotient is genus two, and a square-lift condition must still be imposed. The quotient and index filter below are exact; the integral-point question remains open here.

With \(x=b-i-2,\ y=i+3\), the equation \(\binom{b}{i+5}=3\binom bi\) is
\[
 F(x)=3F(y),\qquad F(X)=X(X^2-1)(X^2-4).
\]
The increasing-half restrictions are exactly \(y\ge4,\ x-y\ge5\), with \(b=x+y-1\), \(i=y-3\). Set \(r=x/y\), \(q=y^2\). These are the two coordinates invariant under simultaneous sign change. The equation becomes
\[
 (r^5-3)q^2-5(r^3-3)q+4(r-3)=0 .
\]
The discriminant gives the genus-two model
\[
 z^2=D(r)=9r^6+48r^5-150r^3+48r+81,\qquad
 q=\frac{z+5(r^3-3)}{2(r^5-3)}.
\]
To see the genus without a singularity computation in the original quintic, the mod-7 gcd of \(D,D'\) is 1 (the nonzero Euclidean remainder degrees are \(4,1,0\)). It is a squarefree sextic in characteristic zero. The denominator \(r^5-3\) is never zero for rational \(r\). A rational point contributes an actual collision exactly when \(q\) is the square of an integer \(y\ge4\), \(ry\) is an integer and \(ry-y\ge5\). For example \((r,z)=(1,\pm6)\) gives the degenerate squares \(q=1,4\), not solutions in the required range. Thus classifying all rational points would suffice, but it is not necessary to classify ones with no square lift.

The position interval also gives an oriented rational approximation to \(\alpha=3^{1/5}\):
\[
 0<\alpha-\frac{x}{y}<\frac2{y^2}.
\]
Indeed \(F(v)/v^5=(1-v^{-2})(1-4v^{-2})\) increases for \(v\ge3\), so \(x>y\) forces \(r^5<3\). Rearranging the quadratic gives \(3-r^5=5(3-r^3)/y^2-4(3-r)/y^4<10/y^2\). The difference-of-powers factor between \(r^5\) and \(\alpha^5\) is greater than 5. Any proposed rational-point method can therefore reject the wrong side of the real branch even before the square test.

An exact monotone integer replay excludes every solution with \(4\le y\le250000\) (hence any admissible row \(b\le500004\)), using no floating arithmetic:
~~~js
const F=x=>x*(x*x-1n)*(x*x-4n);
let x=4n;
for(let y=4n;y<=250000n;y++){
  const target=3n*F(y);
  while(F(x)<target) ++x;
  if(F(x)===target) throw Error("positive quintic solution");
}
~~~
The next step is a certified genus-two rational-point computation, or a descent that attacks just the marked square lift. A search through larger Pascal rows would not address either obligation.
