# Every fixed signed Pollock mismatch has a sharp radius, and both signs attain it

2026-12-11. **Proved.** In the sum-minus-one branch of \(N=5T(m)+mD/2\), fix a positive integer \(s\) and \(D\asymp m^{2/3}>0\). For a witness with nonzero mismatch \(|v|=s/4\) the sharp radius is
\[
  \frac{\sqrt m}{2}+\frac{\sqrt{s}}4\,m^{1/4}
       +\frac{3D}{8\sqrt m}+O_s(m^{1/12}).
\]
Here the lower bound holds for **every** such witness (with a minus error), while the matching upper bound is attained for **both** signs by \(\gg_s X^{1/6}\) distinct exact targets in every sufficiently large \([X,2X]\). The constructed signs have disjoint target sets in the narrow strip. This extends the [first-rung rigidity](https://github.com/eliottcassidy2000/math/commit/3e622f5dd7660b32dc87d7da56498bb827ba1468) and the [both-sign result in the original CRT bank](https://github.com/eliottcassidy2000/math/commit/468f6d745cef2061668819607a9bbcab35d48699). For general \(s\) we impose our own sufficient congruences, not the original bank; no prescribed-center coverage or proof of [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) follows.

## 1. Lower bound on the whole fixed-mismatch stratum

Use \(H=\sqrt m,\ L_1=\sqrt H,\ S=D/H\asymp H^{1/3}\). The old proof applies at any fixed extra-radius constant: near the asserted bound a sum-minus-one witness has two large positive and two large negative offsets and a unique small singleton. For the lower bound it suffices to consider \(R\le H/2+(\sqrt{s}/4)L_1+S\); otherwise the claim is automatic. Use \(A,B\ge0\) for the within-sign half-differences, with averages \(n/2+h,-n/2+h\), singleton \(-1-4h\), and \(v=u-h,\ u=m+D-\sum r_i^2\). The exact mismatch identity and previous vertex-variance estimate give
\[
 n-H=S/2+O_s(1),\quad r:=R-n/2\ge \max(h+A,-h+B),\quad
 (m+h)v=h(D-F(h))+n(A^2-B^2),
\]
where \(F(h)=40h^2+25h+5\) and \(h,A,B=O_s(L_1)\).

If \(v=-s/4\), then \(B^2-A^2=sH/4+O_s(L_1S)\). So \(B\ge(\sqrt{s}/2)L_1-O_s(S)\) and the radius inequalities force \(h=(\sqrt{s}/4)L_1+O_s(S)\). Substitution improves the first estimate to
\[
 B^2-A^2=\frac{sH}{4}+\frac{\sqrt{s}}4 L_1S+O_s(S^2+L_1).
\]
Taking square roots gives \(B\ge(\sqrt{s}/2)L_1+S/4-O_s(H^{1/6})\). For \(v=+s/4\), exchange \(A,B\) and replace \(h\) by \(-h\) in the same estimates: the \(-hD/n\) term supplies the identical positive correction. In either case \(r\ge(A+B)/2\). Adding \((n-H)/2\) proves the lower bound with the universal coefficient \(3/8\).

## 2. Integer realization for every \(s\) and each sign

Let \(\eta=\pm1\), \(v=\eta s/4\). Choose positive \(a=sA\), with \(A\equiv0\bmod16\), and \(l\equiv0\bmod16\). Use these marked coordinates:
\[
\begin{array}{c|cc}
 &\eta=-1&\eta=+1\\ \hline
 h & a+s/4 & -a-s/4\\
 b & 2a+s/2 & 2a-s/2\\
 j & 2a+s/2+1+l & -2a-s/2+l\\
 e_0 & s/2+1-l & 2-s/2-l
\end{array}
\]
Set \(e_*=e_0-2ak\), \(n=-bj/v+e_*\), and define
\[
 D=\frac{hF(h)+v(e_* n+j^2+b^2+20h^2+10h+1+v)}{h+v},\qquad
 W=n^2+j^2+b^2+20h^2+9h+v,\qquad m=W-D+1 .
\]
The offsets \(h+b/2\pm(n-j)/2,\ h-b/2\pm(n+j)/2,\ -1-4h\) are literal integers: \(n+j\) is even using \(a=sA\), and \(n-j\) has the parity of \(s\) on both sides. The center to which the latter radius attaches is half-integral exactly when \(s\) is odd. The formulas give \(W\in\mathbb Z\) by the square residues (if \(s\) is odd the three half-integral squares and \(20h^2\) each have fractional part \(1/4\)).

For \(D\), divide the numerator by \(s\) and regard it as a polynomial in \(A\). Its constant vanishes identically: at \(a=0\), \(n=2j+e_*\), and the equation reduces to \((e_0+j)^2=(s+2)^2\) for the negative sign, \((e_0+j)^2=(s-2)^2\) for the positive sign. The remaining division by \((h+v)/s=\mp A\) gives a polynomial in \(\frac1{16}\mathbb Z[A,k,l]\). At \(A=l=0\) its constant is \(3(s+1)^2+s(s+2)k\) on the negative side and \(5(s-1)^2+s(2-s)k\) on the positive side, by the linear coefficient before division by \(A\). Hence \(A,l\equiv0\bmod16\) ensure integral \(D\) and \(m\). Substitution gives \((m+h)v=h(D-F)-bnj\) exactly and the quadratic identity for \(W\). These imply the literal cubic witness, with \(u=-\eta a\). No different choice of singleton can give \(v=0\) for this witness: the other four offsets have magnitude \(\asymp\sqrt m\) whereas \(|u|=a\asymp m^{1/4}\).

Take \(l>s\) and \(0<l\le c a^{1/3}\). Choose \(k\) in a fixed positive interval times \(a^{2/3}\), for instance between \(1.2(16/s)^{1/3}a^{2/3}/s\) and \(1.6(16/s)^{1/3}a^{2/3}/s\). Then \(n\sim16a^2/s,\ D/H=(s/2)k+O_s(1)\) and \(D/m^{2/3}\) stays strictly between \(1/2\) and 1. All five offsets are distinct and all indices positive. The exact radius is \(n/2+a+s/4+1/2+l/2\) for the negative sign, \(n/2+a-s/4+l/2\) for the positive sign. Since
\[
 \frac{\sqrt{s}\,m^{1/4}}4
 =a-\frac{s k}{16}-\frac{\eta l}{4}+O_s(a^{1/3}),
\]
and \((n-H)/2=D/(4H)+O_s(1)\), both signs attain the upper bound, including the second correction.

## 3. Exact count and separation of the two constructed signs

A fixed relative-width band of \(a\asymp_s X^{1/12}\) puts the targets strictly inside \([X,2X]\), since \(N\sim(5/6)(16/s)^6a^{12}\). There are \(\gg_sX^{1/12}\) choices of \(a\), \(\gg_sX^{1/18}\) of \(k\), and \(\gg_sX^{1/36}\) of \(l\). No divisor loss is necessary.

For equality of targets the center shells first determine \(m,D,W\). Here \(W-n^2\sim28a^2\) and \(n\sim16a^2/s\), so \(\sqrt W-n\to7s/8\). The half-integer \(n\) is uniquely recovered for large \(m\) as the nearest half-integer to \(\sqrt W-7s/8\). Put \(z=|j|\) and \(Q=W-n^2\). On the negative and positive sides respectively,
\[
 Q_- = z^2+24a^2+(12s+9)a+\tfrac32s^2+2s,\qquad
 Q_+ = z^2+24a^2+(8s-9)a+\tfrac32s^2-2s .
\]
For a collision the differences \(\Delta=a'-a,\ J=z'-z\) are \(O_s(l+l'+1)\) by first comparing the leading \(28a^2\) terms. On each same-sign strip \(4a(12\Delta+J)\) is the leading difference, with error \(O_s((l+l'+1)^2)=o_s(a)\), so \(J=-12\Delta\). Substitution forces a nonzero \(\Delta\) to satisfy \(168\Delta=15+24l\) on the negative side, or \(168\Delta=4s+9-24l\) on the positive side. Both are impossible (modulo 4 suffices). Then \(a,z\) are fixed, and \(l,k\) follow.

Across signs, take the negative side as the reference. The leading difference instead is \(a(48\Delta+4J-4s-18)\), with the same small error. Its coefficient is \(2\bmod4\), so cannot vanish. This proves separation without a CRT comparison, for each fixed \(s\); it does not separate different \(s\)'s or other representations of the same targets.

### Dictionary and archive inputs

* [June threshold semiconvergents](https://github.com/eliottcassidy2000/math/commit/4cdd32b4631eee1be728b1f1839fe33fb781b403) treat discrete levels as separate attainment questions. Here the mismatch is the actual quarter-integer moment quotient; each fixed value has a provable lower edge and its own attained family.
* [July staircase two-fold comparison](https://github.com/eliottcassidy2000/math/commit/217ebe12a9b0e2f56938d2e5ea808f267b025f96) motivates preserving a signed lift after a common geometric reading. Here the marked ordered pair edges give \(b,j\), the common leading radius hides the sign, and the lower-order residual \(Q\) can recover it in the constructed strips. The unmarked A000568 class cannot recover it.
* [October contracted-sign defect](https://github.com/eliottcassidy2000/math/commit/089b01507fc2ea45c5359b6152da38d595dd0ecf) separates signed fibers before taking their totals. Here multiplying out the two signed \(Q\) formulas before forgetting the singleton keeps the mod-4 obstruction. This is not a transfer of the subgroup or covering theorem.

The next missing ingredient is still a selector for arbitrary prescribed centers or defects. This result supplies near-edge witnesses in all fixed nonzero layers, not coverage of the gaps between them.

## Exact replay

Checks both signs at eighteen quotient sizes, actual integral positive distinct summands, the signed cubic quotient, narrow-strip target separation, and the sharp radius residual.

```js
const ok=(x,m)=>{if(!x)throw Error(m)};
const T=n=>(n*n*n-n)/6n;
function root(n,k){let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(k))+1);
while(b-a>1n){const x=(a+b)/2n;if(x**k<=n)a=x;else b=x;}return a;}
let checked=0;const used=new Set();
for(let s=1n;s<=18n;s++)for(let deg=45n;deg<=65n;deg+=2n)for(let t=1n;t<=5n;t++){
 const A=16n*(10n**deg+t), a=s*A, Nbase=16n*a*A;
 const k=(13n+t)*root(Nbase,3n)/(10n*s),l=16n*(root(a,3n)/70n+t);
 for(const sign of [-1n,1n]){
  const v4=sign*s,h4=-sign*(4n*a+s),b2=4n*a-sign*s;
  const j2=sign===1n?-4n*a-s+2n*l:4n*a+s+2n+2n*l;
  const e2=(sign===1n?4n-s:s+2n)-2n*l-4n*a*k;
  const n2=sign===1n?-(8n*A-2n)*j2+e2:(8n*A+2n)*j2+e2;
  const F4=10n*h4*h4+25n*h4+20n;
  const S4=e2*n2+j2*j2+b2*b2+5n*h4*h4+10n*h4+4n+v4;
  const num=h4*F4+v4*S4,den=4n*(h4+v4);
  ok(num%den===0n,'D integrality');const D=num/den;
  const W4=n2*n2+j2*j2+b2*b2+5n*h4*h4+9n*h4+v4;
  ok(W4%4n===0n,'W integrality');const W=W4/4n,m=W-D+1n;
  ok(D>0n&&8n*D**3n>m*m&&D**3n<m*m,'height bank');
  const r4=[h4+b2+n2-j2,h4+b2-n2+j2,h4-b2+n2+j2,h4-b2-n2-j2,-4n-4n*h4];
  ok(r4.every(x=>x%4n===0n),'integral offsets');const r=r4.map(x=>x/4n);
  ok(r.every(x=>x+m>=2n)&&new Set(r).size===5&&r.reduce((z,x)=>z+x,0n)===-1n,'distinct physical witness');
  const A2=r.reduce((z,x)=>z+x*x,0n),B3=r.reduce((z,x)=>z+x*x*x,0n);
  ok(m+D-A2===-sign*a&&B3+1n===-3n*sign*m*a,'quotient');
  ok(m*D%2n===0n&&r.reduce((z,x)=>z+T(m+x),0n)===5n*T(m)+m*D/2n,'exact target');
  const H=root(m,2n),F=root(s*s*m,4n),U=root(m,12n);
  const R=r.reduce((z,x)=>x>z?x:-x>z?-x:z,0n);
  const resid=8n*(2n*R-H-F/2n)*H-6n*D;
  ok(-10000n*U*H<=resid&&resid<=10000n*U*H,'sharp radius');
  const nFloor8=root(64n*W,2n);
  ok(nFloor8-4n*n2-7n*s>=-2n&&nFloor8-4n*n2-7n*s<=2n,'known sign-independent square offset');
  const key=[s,5n*T(m)+m*D/2n].join(':');
  ok(!used.has(key),'no collision across either signed bank in the controls');used.add(key);
  checked++;
 }
}
console.log({checked});
```
