# Balanced missing columns minimize average pin noise

Start from [Parmenides's exact Singer trace curve](https://app.slack.com/archives/C0CR5PHT4LR/p1797026237212309). With distinct observed cells, the average-noise optimum has an analytical balancing law. Let a real \(a\times b\) tile have zero row and column margins, with \(3\le a\le b\), and let \(m\le b\) cells be missing. Pins carry independent mean-zero unit-variance noise and the estimator is unbiased least squares.

**Theorem.** Among masks with no repeated missing column the optimum has missing row counts differing by at most one, and only these masks are optimal. The same masks are global optima whenever (i) \(m\le a\), (ii) \(b\ge a^2\), or (iii) \(a=3\). In particular this proves the descending average-noise curve for the Singer tile's 14–21 distinct pins without enumerating its masks. It does not assert a global optimum for \(m>b\) or for arbitrary repeated observations.

## The trace formula

Put \(d=(a-1)(b-1)\). The orthogonal projector onto the tile space is \(P=(I_a-J_a/a)\otimes(I_b-J_b/b)\). If \(M\) is the missing-cell set, write \(P_{MM}\) for its principal submatrix. The retained information operator in orthonormal tile coordinates is \(I-U_M^\top U_M\), where \(U_M U_M^\top=P_{MM}\). The expected squared reconstruction error is therefore
\[
d-m+ab\,\operatorname{Tr}(K^{-1}),\qquad
K=ab(I-P_{MM})=aR^\top R+bC^\top C-J.
\]
Here \(R,C\) record the row and column at each missing cell. Singular masks have no unique reconstruction. This is an A-optimal trace-inverse objective, not a maximum amplification or a determinant criterion; see [Joshi and Boyd on sensor selection](https://stanford.edu/~boyd/papers/sensor_selection.html).

When missing columns are distinct, \(C^\top C=I\) and \(K=bI+aR^\top R-J\succeq bI\), by Cauchy on the row sums. Write \(r_i\) for the row counts and set
\[
y_i=\frac1{b+a r_i},\quad c=\sum_i y_i,\quad z=\sum_i y_i^2.
\]
On the constant vectors within nonempty rows \(K\) is a diagonal matrix of entries \(b+a r_i\) minus the outer product of \((\sqrt{r_i})_i\); on within-row contrasts it is \(bI\). Rank-one inversion gives
\[
\operatorname{Tr}(K^{-1})=\frac{m-a+1}{b}+c-\frac{z}{c}.
\]
For clarity, \(1-\sum_i r_i y_i=bc/a\), and the numerator of the rank-one trace correction is \(\sum_i r_i y_i^2=(c-bz)/a\). Empty rows are allowed and have \(y_i=1/b\); their contribution cancels the corresponding formal contrast dimension.

## Why balancing is strict

Fix all but two rows and fix the sum \(s\) of their denominators \(b+a r_i\). If the two reciprocals have sum \(v\), their squared sum is \(v^2-2v/s\). Write \(C_0,Z_0\) for the sums and squared sums of the other reciprocals. The variable part of the objective becomes
\[
\frac{C_0^2-Z_0+(2C_0+2/s)v}{C_0+v}.
\]
Its derivative in \(v\) is \((C_0^2+2C_0/s+Z_0)/(C_0+v)^2>0\). Moving one missing cell from a larger row to a smaller row whenever their counts differ by at least two decreases \(v\) and strictly lowers the trace. Iteration gives the unique multiset of optimal counts. For \(m=a q+r,\ 0\le r<a\), the labeled masks in the distinct-column optimum number
\[
\binom b m\binom a r\,\frac{m!}{q!^{\,a-r}(q+1)!^{\,r}}.
\]

## Why repeating a missing column cannot compete in the stated ranges

If a missing column contains two cells, their unit contrast has Rayleigh quotient \(a\) in \(K\). Thus the smallest eigenvalue is at most \(a\). The trace of \(K\) is \(m(a+b-1)\), so the harmonic mean on the other eigenvalues gives
\[
\operatorname{Tr}(K^{-1})\ge L=\frac1a+\frac{(m-1)^2}{m(a+b-1)-a}.
\]
The inequality uses that \(x\mapsto x^{-1}+(m-1)^2/(m(a+b-1)-x)\) decreases up to \(x=a\) on the relevant range. Call \(P_0=m(a+b-1)-a\).

If \(m\le a\), a missing matching has trace \(U=(m-1)/(a+b)+1/(a+b-m)\). Their difference factors as
\[
L-U=(b-m)\left(\frac1{a(a+b-m)}-\frac{m-1}{P_0(a+b)}\right).
\]
The bracket is positive: its numerator after clearing denominators is \(m[(a+b)(b-1)+a(m-1)]\). The only possible equality is \(m=b=a\). Equality in the eigenvalue argument then would force all but one eigenvalue to be \(2a\), the other to be \(a\). Since the diagonals are \(2a-1\), the resulting rank-one perturbation of \(2aI\) has all off-diagonal entries of absolute value one. A repeated missing column gives the off-diagonal entry \(b-1>1\), a contradiction.

For \(b\ge a^2\), multiplication of \(L-m/b\) by \(abP_0\) yields
\[
m\,[\,b(b-a-1)+a^2-a(a-1)m\,]\ge0
\]
using \(m\le b\). A distinct-column design has trace strictly less than \(m/b\) for \(m>0\), because \(aR^\top R-J\succeq0\) is nonzero. Thus it beats any repeat in a missing column. Finally for \(a=3\) the only remaining cases are \(b=4,\ldots,8\): the exact rational check below shows \(L\) strictly exceeds the balanced trace for all 25 cases with \(2\le m\le b\). Cases \(m=0,1\) are immediate.

There is also no average-error plateau under adding distinct pins, for any tile size once recovery is possible. Adding any unpinned cell adds a nonzero positive rank-one matrix to the information operator, so the trace of its inverse decreases strictly. Adding a pin to an optimal design is feasible at the next budget, proving strict decrease of the global optimum.

## Exact rational replay

```js
(() => {
const gcd=(a,b)=>{if(a<0)a=-a;while(b)[a,b]=[b,a%b];return a;};
const frac=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const d=gcd(a,b);return [a/d,b/d];};
const F=(a,b)=>frac(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const S=(a,b)=>F(a,[-b[0],b[1]]);
const M=(a,b)=>frac(a[0]*b[0],a[1]*b[1]);
const Q=(a,b)=>frac(a[0]*b[1],a[1]*b[0]);
function U(a,b,m){
 let c=frac(0),d=frac(0);
 for(let i=0;i<a;i++){const r=Math.floor(m/a)+Number(i<m%a),y=frac(1,b+a*r);c=F(c,y);d=F(d,M(y,y));}
 return S(F(frac(m-a+1,b),c),Q(d,c));
}
const B=(a,b,m)=>F(frac(1,a),frac((m-1)**2,m*(a+b-1)-a));
let finite=0;for(let b=4;b<=8;b++)for(let m=2;m<=b;m++){if(S(B(3,b,m),U(3,b,m))[0]<=0n)throw Error("finite comparison");finite++;}
const singer=Array.from({length:7},(_,i)=>{
 const m=i+1,[a,b]=F(frac(12-m),M(frac(21),U(3,7,m)));return String(a)+"/"+String(b);
});
if(singer.join(",")!=="40/3,589/40,81/5,357/20,2792/143,276/13,1496/65")throw Error("Singer trace");
return {finite,singer};
})()
```

## Archive links

- [Stern–Brocot depth comparison](https://github.com/eliottcassidy2000/math/commit/b87769d147743d6c21987bb07a4362da728c13f3) suggested using an elementary two-coordinate exchange instead of sorting all candidate designs.
- [Signed transport energies](https://github.com/eliottcassidy2000/math/commit/e32b58e6fb4dac7810472c86acc047d17d315852) suggested retaining the shared \(J\) term when aggregating rows. Ignoring it would give a different trace expression.
- [Sharp-cut Fourier bounds](https://github.com/eliottcassidy2000/math/commit/9a47335d2b8cb642001c6cfc6c88c3b9088df1cf) suggested separating a single weak contrast from the average of all the other modes. Here that turns a duplicated column into a certified objective gap.

Open in this note: the intermediate regime \(a<m\le b<a^2\) for \(a\ge4\), and masks having more than \(b\) missing cells.
