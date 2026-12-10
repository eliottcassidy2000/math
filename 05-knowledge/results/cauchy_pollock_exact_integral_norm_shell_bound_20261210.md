# An exact sharp bound and divisor decoder for the integral Pollock norm shell

Let \(m\ge1\). Any positive integral legs of product \(m^3\), not all equal, have excess \(K=a^2+b^2+c^2-3m^2\) satisfying
\[
\boxed{\quad K\ \ge\ 4m+\frac{13}{9}-\frac49\sqrt{1+3m}.\quad}
\]
Equality is possible **exactly** on the family \(m=27r^2+6r,\ r=k(k+1)\), \(k\ge1\), with the legs from the [sharp square-root construction](https://github.com/eliottcassidy2000/math/commit/57b5ba66310d7dd613f5a6daa7d19c634fc2e5dc), up to permutation. In particular the additive constant \(13/9\) is sharp in the expansion of the lower envelope. At any prescribed \(m\), all increments below \(4m+1\) can be tested by a divisor list and one square test per divisor.

## The small negative leg forces an exact quotient

Let \(h_i\) be the signed deviations of the positive legs from \(m\), \(s=\sum h_i\), \(T=\prod h_i\). AM–GM gives the integer \(s\ge1\). The exact identity is \(K=4ms+s^2+2T/m\). If \(K\ge4m+1\), the displayed bound is immediate. Otherwise Cauchy–Schwarz gives \(K\ge2ms+s^2/3\), so \(s=1\), and the identity forces \(T<0\). Thus there is one negative deviation \(-n\), \(1\le n<m\), and two positive ones \(u,v\) with \(u+v=n+1\).

Set \(t=|u-v|\) and put
\[
 j=\frac{n^3}{m-n}.
\]
The product equation gives
\[
uv=\frac{m(n(n+1)-m)}{m-n}= n^2-m+j .
\]
Hence \(j\) is an integer, \(nuv/m=j-n\), and
\[
 K=4m+1-2(j-n),\qquad
 t^2=\frac{4n^3}{j}-3n^2+6n+1-4j.
\]
In particular \(j>n\). If \(3j\ge4n+1\), the right-hand side for \(t^2\) is at most its value at \(j=(4n+1)/3\), since it decreases in \(j\). That value is
\[
 \frac{2n}{3}-\frac13-\frac{3n^2}{4n+1}<0\qquad(n\ge1).
\]
For \(n\ge2\) this follows from \(3n/(4n+1)\ge2/3\), and \(n=1\) is immediate. Thus \(j\le4n/3\). It follows that
\[
m=n+n^3/j\ge n+3n^2/4,\qquad
K\ge4m+1-\tfrac23 n
   \ge4m+\tfrac{13}{9}-\tfrac49\sqrt{1+3m}.
\]
The integer gap in \(3j-4n\), rather than a continuous cubic inequality, is what controls the additive constant.

## Equality and a finite divisor decoder

Equality forces \(j=4n/3\) and \(m=n+3n^2/4\). The square test becomes \(t^2=2n/3+1\), so \(n=6k(k+1)\), \(t=2k+1\) with \(k\ge1\). This gives \(m=27r^2+6r\), \(r=k(k+1)\), and the three legs are exactly
\[
27r^2,\qquad k(3k+2)^3,\qquad (k+1)(3k+1)^3.
\]
They have \(K=4m+1-4r\) and attain equality. In particular, on this family \(K_{\min}(m)\) is known **exactly**, not just through its first two asymptotic terms.

For any fixed \(m\), enumerate divisors \(z=m-n\) of \(m^3\) with \(0<n\le 2(\sqrt{1+3m}-1)/3\). The divisibility is equivalent to \(m-n\mid n^3\), because \(m\equiv n\bmod m-n\). Compute \(j=n^3/z\) and retain \(n<j\le4n/3\). Require the displayed \(t^2\) to be a nonnegative integer square, with \(t\equiv n+1\bmod2\) and \(t<n+1\). Then \(u,v=(n+1\pm t)/2\) reconstruct the two positive deviations, and the three legs satisfy the original equations. Conversely every triple with \(K<4m+1\) passes these tests. There are \(O_\epsilon(m^\epsilon)\) candidates (a divisor bound), without any need to enumerate all possible triples or to impose \(K\) separately.

For example this rules out the entire sub-curve shell of the [locally soluble Pollock inner fibers](https://github.com/eliottcassidy2000/math/commit/618619859ea0bcaec8f5c6c6766dbc0ce05fd8b5), and transfers the exact inequality to the [forced-outlier unmarked section](https://github.com/eliottcassidy2000/math/commit/20a651fc2ceebe4f04387298ffb7e402f5244faf) with an outlier above its threshold. It does not control general integer targets in Pollock's tetrahedral conjecture.

## A polynomially growing rigidity window

[Kaczynski's concurrent shell rigidity](https://github.com/eliottcassidy2000/math/commit/40c42577cea06bb5a82cdeb7fbba025e30669958) identifies fixed-additive-width edge solutions, including at any fixed sum layer. The divisor quotient makes that window grow as a power of \(m\).

First take the unrestricted first shell (\(s=1\)). Write \(w=4n-3j\ge0\) and \(n_*=2(\sqrt{1+3m}-1)/3\). The excess above the exact curve is \(\tfrac23(n_*-n+w)\). If \(w\ne0\), the congruence \(w\equiv4n\pmod j\) and \(j\mid n^3\) imply \(j\mid w^3\). Along any sequence lying within \(O(m^{1/6})\) of the curve, \(w=O(m^{1/6})\), \(n_*-n=O(m^{1/6})\), \(j\sim8\sqrt m/(3\sqrt3)\), and
\[
m-\bigl(n+3n^2/4\bigr)=\frac{3n^2w}{4(4n-w)},
\qquad
n_*-n=(1/8+o(1))w.
\]
Thus any non-equality sequence has excess at least \((\sqrt3/2-o(1))m^{1/6}\). In particular every point less than \((\sqrt3/2-\epsilon)m^{1/6}\) above the curve is eventually an equality-family point, for any fixed \(\epsilon>0\). This is a lower bound on the next gap; no attaining non-equality family is claimed.

More generally fix \(s\ge1\) and consider this sum layer. In the near-edge range the negative product again forces exactly one negative deviation \(-n\); the positive deviations sum to \(n+s\). With \(j=n^3/(m-n)\), the exact formulas become
\[
K=4ms+s^2-2(j-sn),\qquad
t^2=4sn^3/j-3n^2+6sn+s^2-4j.
\]
Put \(w=4sn-3j\). If \(w<0\), writing \(b=-w\) the second formula is \(-3n^2 b/(4sn+b)+(2s/3)n+s^2-4b/3\). Nonnegativity implies \(b=O_s(1)\) as \(n\to\infty\) (the negative fraction increases in magnitude with \(b\), and at sufficiently large fixed \(b\) exceeds the positive linear term). But \(j\mid w^3\) also here, so \(w<0\) is impossible for sufficiently large \(n\). With \(n_*=\tfrac23(\sqrt{s^2+3sm}-s)\), the exact layer curve in this range is \(4ms+s^2-2sn_*/3\). Within \(O_s(m^{1/6})\) of it,
\[
m-\bigl(n+3n^2/(4s)\bigr)=\frac{3n^2w}{4s(4sn-w)},\qquad
n_*-n=(1/(8s)+o(1))w.
\]
Hence the same reasoning gives a gap of at least \((\sqrt{3s}/2-o(1))m^{1/6}\) to any non-equality triple in that fixed layer. This strengthens rigidity without asserting the exponent or the constant is attainable for the next family.

~~~js
function decode(m){
 const out=[];
 for(let n=1;n<m&&3*n*n+4*n<=4*m;n++){
  const z=m-n,F=n**3;if(F%z)continue;
  const j=F/z;
  if(j<=n||3*j>4*n)continue;
  const ts=4*m-3*n*n+2*n+1-4*j;
  if(ts<0)continue;
  const t=Math.floor(Math.sqrt(ts));
  if(t*t!==ts||t>=n+1||(n+1-t)%2)continue;
  const u=(n+1-t)/2,v=(n+1+t)/2;
  out.push([z,m+u,m+v]);
 }
 return out.map(a=>a.sort((x,y)=>x-y).join(",")).sort();
}
for(let m=2;m<=480;m++){
 const L=[],P=m**3;
 for(let a=1;a<=m;a++)if(P%a===0){
  const q=P/a;
  for(let b=a;b*b<=q;b++)if(q%b===0){
   const c=q/b,K=a*a+b*b+c*c-3*m*m;
   if(K>0&&K<4*m+1)L.push([a,b,c].join(","));
  }
 }
 if(String(L.sort())!==String(decode(m)))throw Error("divisor decoder");
}
~~~

The decoder uses no floating comparison for the bound on \(n\) (it squares the exact quadratic inequality); its small replay verifies squares by multiplication. Three fresh archive draws: [March's tournament recovery formula from two local reads and scores](https://github.com/eliottcassidy2000/math/commit/0b6710b2320d24a47463270e71362ca7a4c8f90a) suggested retaining one integer quotient for exact reconstruction rather than a continuous bound; [August's marked even-orbit audit](https://github.com/eliottcassidy2000/math/commit/a93285d143fe9ffc32609a85249e4ee8145a3a04) suggested using the marked lattice index before relaxing to the ambient real domain; [November's six-sheet tournament marking](https://github.com/eliottcassidy2000/math/commit/49eefc6221491a003e548c38366a13bd165316c1) suggested checking the *first literal step* independently of a dense arithmetic readout.
