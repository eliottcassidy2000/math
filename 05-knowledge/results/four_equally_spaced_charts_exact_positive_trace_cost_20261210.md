# Exact positive trace cost on every four-point integral grid

December 10, 2026. [Gauss's four-node calculation](https://github.com/eliottcassidy2000/math/commit/236b844b17edf5b7f41b61af182ab241a6e2260b) gives determinant \(65\) at spacing two. Across all positive integer spacings the answer is a single degree-five polynomial, except at spacing one.

For the order with nodes \(0,s,2s,3s\), let \(D(s)\) be the least determinant of a positive integral bilinear form for which the coordinate is self-adjoint. Then
\[
D(1)=4,\qquad D(s)=(s-1)(2s+1)(2s^3-s-1)\quad(s\ge2).
\]
For \(s\ge2\) the unique optimizer up to reversal has signed twist values \((-(s-1),\,1,\,-(2s^3-s-1),\,2s+1)\). Thus the cost grows as \(4s^5\), rather than the order \(s^3\) given by the leading-coefficient condition alone.

## Newton constraints and residue compression

The [balanced trace reduction](scaled_cyclotomic_positive_balanced_trace_determinant_gap_20261210.md) realizes each candidate by twist values \((-a,b,-c,d)\) with positive integral magnitudes and determinant \(abcd\). Newton interpolation in the integral monic basis gives precisely
\[
s\mid a+b,\qquad 2s^2\mid a+2b+c,\qquad 6s^3\mid a+3b+3c+d .
\]
The proposed tuple is feasible. Its determinant is strictly below \(4s^5\).

The first two congruences and the third modulo \(s\) force \(a,c\) to have a common residue, with \(b,d\) in the opposite residue. Adding the same integer to \(a,c\) and subtracting it from \(b,d\) preserves all constraints. Along that motion the log of the product is strictly concave on the positive interval. For a nonzero residue, a minimizing residue must therefore be \(1\) or \(-1\), since both endpoint choices \(1,s-1\) preserve positivity for the same quotient data. A zero residue cannot minimize for \(s\ge2\): all four coordinates are at least \(s\), so the shifts \(+1,-1\) are both possible, and one strictly improves the product. By reversal it suffices to use residue \(-1\) for \(a,c\). Write
\[
a=(A+1)s-1,\quad c=(C+1)s-1,\qquad b=Bs+1,\quad d=Es+1 ,
\]
with nonnegative offsets. The remaining constraints are
\[
2s\mid A+2B+C+2,\qquad 6s^2\mid A+3B+3C+E+4.
\]

## Large spacings: four possible locations for the largest magnitude

Assume \(s\ge40\) and \(abcd<4s^5\). The largest magnitude is at least \(3s^3/4\) by the positive third Newton sum; the other three have product less than \(6s^2\). If the largest is \(b\) or \(d\), the other of that sign must be \(1\) and \(A,C\le6\): \(a,c\ge s-1\) force the small same-sign magnitude below 7 and \(a,c<7s\). If the largest is \(a\) or \(c\), then \(bd<7s\) and at least one of \(b,d\) is \(1\). If the other exceeds one, the smaller of \(a,c\) is less than \(6s\), and its offset is at most five; also \(B,E\le6\).

- **Largest \(d\):** \(B=0\) makes \(0<A+C+2<2s\), impossible.
- **Largest \(b\):** \(E=0\). Eliminating \(B\) modulo \(s\) gives \(-A+3C+2\equiv0\pmod{2s}\), so \(A=3C+2\). The top congruence gives \(B=2s^2m-2C-2\) with \(m\ge1\). The product is at least \((3s-1)(s-1)(2s^3-14s+1)>4s^5\).
- **Largest \(a\):** Eliminating \(A\) gives \(B+2C+E+2\equiv0\pmod{2s}\). If \(b,d\) are not both one, the bounded offsets make the left side strictly between zero and \(2s\). Otherwise \(C=ks-1\), \(1\le k\le6\) by the bound on \(c\). The top congruence gives \(a=6s^3m-3ks^2-1\), \(m\ge1\). This gives product at least \((s^2-1)(6s^3-18s^2-1)>4s^5\).
- **Largest \(c\):** Eliminating \(C\) gives \(E-2A-3B-2\equiv0\pmod{6s}\). If \(b=d=1\), then \(A=3sk-1\), \(1\le k\le2\), and the top congruence gives \(c=2s^3m-ks^2-1\), \(m\ge1\). The product is at least \((3s^2-1)(2s^3-2s^2-1)>4s^5\). Otherwise the bounded offsets yield \(E=2A+3B+2\). Since \(E>0\) and one of \(B,E\) is zero, \(B=0\), \(E=2A+2\), \(C=2s^2m-A-2\) with \(m\ge1\). At \(A=0,m=1\) this is the proposed optimizer. Increasing \(m\) raises the product. If \(A\ge1\), then \(a>2(s-1)\), \(d>2s+1\), and \(c\ge2s^3-6s-1>(2s^3-s-1)/2\); the product strictly exceeds the proposed value.

Thus the optimizer and its value are exact for \(s\ge40\).

## Finite certificate for spacings 1 through 39

By reversal assume \(a\le d\), so \(a^2bc\) is a lower bound for the determinant. For fixed \(a,b\), admissible \(c\)'s form a progression of step \(2s^2\), and the required residue of \(d\) is periodic in that progression with period \(s\). Keep just the first period, and for each entry choose the least positive \(d\) in its residue of size at least \(a\). This cannot omit a minimizer since repeating a period increases \(c\) without altering the best \(d\). The following exact-integer JavaScript checks all 39 spacings (3,340,620 triples); all intermediate integers fit below \(2^{53}\).

~~~js
let tested=0;
for(let s=1;s<=39;s++) {
  const z=6*s**3, z2=2*s*s;
  const expected=s===1 ? 4 : (s-1)*(2*s+1)*(2*s**3-s-1);
  let best=expected,hits=[];
  for(let a=1;a*a<=best;a++)
    for(let b=s-a%s;a*a*b<=best;b+=s) {
      const c0=z2-(a+2*b)%z2;
      for(let c=c0;c<c0+s*z2&&a*a*b*c<=best;c+=z2) {
        let d=z-(a+3*b+3*c)%z;
        if(d<a)d+=Math.ceil((a-d)/z)*z;
        const P=a*b*c*d; tested++;
        if(P<best){best=P;hits=[];}
        if(P===best)hits.push([a,b,c,d]);
      }
    }
  const wanted=s===1 ? "1,2,1,2" : [s-1,1,2*s**3-s-1,2*s+1].join(",");
  if(best!==expected||hits.join(";")!==wanted)throw Error("spacing "+s);
}
if(tested!==3340620)throw Error("replay size");
~~~
