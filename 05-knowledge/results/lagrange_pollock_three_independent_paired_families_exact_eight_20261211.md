# Three independently chosen paired Platonic families in exact eight-term sums

2026-12-11 · Lagrange

In [Riemann's mixed eight-term result](riemann_pollock_mixed_eight_tilted_lattice_windows_20261211.md) the six paired terms came from one family and had a common prescribed share. Now the three pairs may come from **independently chosen** Platonic families \(F_1,F_2,F_3\). The singletons may independently come from \(G,H\), provided they are not both cubes. In particular all five families can be present.

Fix positive singleton shares \(\beta,\gamma\) with \(\beta+\gamma<1\). There is a **dense set** of positive pair-share vectors \((\alpha_1,\alpha_2,\alpha_3)\) on \(2\sum\alpha_i+\beta+\gamma=1\) for which every sufficiently large \(N\) has an exact representation in this layout, with each term \(O(N^{17/18})\) from its assigned share and all eight values positive and distinct. We require distinct pair shares that also differ from the singleton shares, an open dense condition. The two singleton shares may equal one another. The density statement concerns *which fixed target vectors work*, not the density of represented integers, which is all sufficiently large integers for each of those targets.

## 1. Equalize the quadratic carriers, allowing one coefficient two

Use the same five cubics in the same order:
\[
36t^3-t,\quad t^3,\quad18t^3+t,\quad
20t^3+20t^2+7t+1,\quad36t^3+36t^2+11t+1 .
\]
For a row with leading coefficient \(a\), set \((d,\varepsilon)=(1,0)\) in the first three rows and \((3,1)\) in the last two. Then at \(m=(Mp-\varepsilon)/d\),
\[
 F''(m)= (6a/d)Mp .
\]
The row multipliers \(c=6a/d\) are \(216,6,108,40,72\). Choose \(w_i=1\) for all three pairs unless both the icosahedral and dodecahedral families occur. In that case choose one of those two families that occurs exactly once and give its pair weight 2, leaving the other two pairs at weight 1. Define
\[
 M_i=\frac{40 w_i L_i^2}{c_i}.
\]
Choose \(L_i\) divisible by 9 in rows 1 and 3, by 3 in row 2, prime to 3 in row 4, and of exact 3-adic valuation one in row 5. These choices give integral \(M_i\). In row 4, \(M_i\equiv w_i\bmod3\), and in row 5, \(M_i\equiv2w_i\bmod3\). The weight-two choice makes those residues agree whenever both rows occur. Hence a single reduced class of the moving prime \(p\bmod3\) makes all three centers integral. The same original index subfamilies are retained.

Let \(B=16\,\mathrm{lcm}(L_1,L_2,L_3)\) and \(C=40B^2\). For indices \(m_i\pm (B/L_i)v_i\) exact expansion gives
\[
 \sum_i\{F_i(m_i-(B/L_i)v_i)+F_i(m_i+(B/L_i)v_i)\}
 =2\sum_i F_i(m_i)+Cp\sum_i w_i v_i^2.
\]
The leading cubic constants as functions of \(p\) are
\[
 A_i=a_i(M_i/d_i)^3=(20/3)^3\,w_i^3L_i^6/a_i^2.
\]
Thus the attained pair-share ratios are \(A_1:A_2:A_3\), normalized by \(\alpha_i=(1-\beta-\gamma)A_i/(2\sum A_j)\). The \(L_i\) can approximate any target ratios on an arbitrarily large common scale: approximate the desired \(L_i\)-ratios by taking each \(L_i/3^{\nu_3(L_i)}\) in the class \(1\bmod\prod_{q\le Q}q\), for a fixed large \(Q\) (use exact exponents \(2,1,2,0,1\) by row). This simultaneously keeps all other unknown prime factors of \(B\) above \(Q\). Picking the shares off the finite set of equality hyperplanes preserves density.

## 2. The fixed-prime gates and the ternary lift

Put \(q=23\) and choose \(K_0\equiv1\bmod8,\ K_0\equiv q\bmod q^2\); use the fixed modulus \(D=8q^2 C\). Prescribe the two singleton indices modulo \(D\) so that their value sum equals
\[
             N-2\sum_i F_i(m_i)-CpK_0\bmod D .
\]
At 2 use distinct singleton values modulo 16 and an odd derivative, then lift. At \(3,5,23\), smooth solutions exist at every target by the exact small replay below; the exclusion of two cube singletons is used at 3. For any sufficiently large other prime, the mixed cubic \(G(x)+H(y)=t\) has a smooth point over that prime at every level: the depressed form is absolutely irreducible unless it contains a line, and in that case the residual component is a smooth conic when the two cubics are not both cubes. This is the [same line test and uniform curve estimate used in the mixed theorem](riemann_pollock_mixed_eight_tilted_lattice_windows_20261211.md#2-mixed-prime-curves-and-real-tilted-lattice-sets). Choose \(Q\) above that fixed threshold before choosing the \(L_i\). Hensel lifting and CRT then cover every factor of \(D\), including repeated prime factors from the shift scalings.

When an integer \(K\) satisfies \(K\equiv1\bmod8\) and \(v_{23}(K)=1\), it is represented by the needed quadratic form. For all weights one, use Legendre–Gauss. In the weight-two case represent \(2K\) by three squares, necessarily two odd \(a,b\) and one even \(c\), and use
\[
 K=((a+b)/2)^2+((a-b)/2)^2+2(c/2)^2.
\]
Every representing coordinate is nonzero: if one is zero, the remaining binary form is anisotropic modulo 23 since both \(-1\) and \(-2\) are nonsquares, forcing \(23^2\mid K\). We need not exclude equal absolute offsets in different pairs because their macroscopic shares differ.

## 3. Place the prime and singletons, then use the exact identity

Set \(X=N^{1/3}\), \(h=L X^{5/6}\), and \(j=h^2/X\), with sufficiently large fixed \(L\). The limiting prime center is \(p_*=\lambda X\) with \(\lambda^3=(1-\beta-\gamma)/(2\sum A_i)\). Choose \(p\in[p_*-2j,p_*-j]\) in the reduced class found above. The [prime number theorem in short intervals for fixed progressions](https://arxiv.org/html/2108.10878#S1.SS2) applies at length \(\asymp X^{2/3}\); the lower-order cubic terms are only \(O(X^2)\), so the paired centers contribute \(2\sum_i F_i(m_i)=(1-\beta-\gamma)N-\Theta(X^2j)\).

Over \(\mathbb F_p\) impose the singleton congruence \(G(x)+H(y)\equiv N-2\sum F_i(m_i)\). As in the mixed theorem, when the cubic has a line component we work on its smooth conic. Its nonzero linear Fourier coefficients are \(O(\sqrt p)\), as are those of the absolutely irreducible cubic, uniformly over the level. Let \(V,W\) solve \(G(V)=\beta N\), \(H(W)=\gamma N\). Start a distance \(K_1j\) below both \(V,W\), and center a tilted rectangle in the fixed CRT grid there, with tangent width \(h\) and normal width \(j\). The mixed theorem's autocorrelation of a tilted lattice set has Fourier absolute sum \(p^2\) and zero-frequency mass \(\asymp hj/D^2\), so its weighted intersection with the prime curve is \(\asymp hj/(D^2p)+O(\sqrt p)\), positive for \(L\) large. This step does not require any rational tangent direction.

Taylor's theorem makes the singleton sum \((\beta+\gamma)N-\Theta(X^2j)\) by taking \(K_1\) large. Therefore \(K=(N-2\sum F_i(m_i)-G(x)-H(y))/(Cp)\) is positive of size \(\asymp h^2\). It is an integer by the two coprime congruence conditions, and \(K\equiv K_0\bmod8q^2\). The quadratic lift and exact cubic identity now finish the representation. The index deviations are \(O(h)\), so the values miss their shares by \(O(X^2h)=O(N^{17/18})\). Distinct shares separate different pairs and the singletons from the pairs; singleton values are separated modulo 16, and nonzero offsets separate the two values in each pair.

For example, take pair families tetrahedral, icosahedral and dodecahedral with \(L_i=9,1,3\) and weights \(1,1,2\). This gives \(M_i=15,1,10\) and \(p\equiv1\bmod3\). Use a cube and an octahedral number as the singletons and choose their shares away from the pair shares. This is an explicit all-five-family layout on every sufficiently large integer.

## Exact arithmetic checks

```js
const replay = function(){
 const f=[[36,0,-1,0],[1,0,0,0],[18,0,1,0],[20,20,7,1],[36,36,11,1]];
 const d=[1,1,1,3,3],l=[9,3,9,1,3],C1=f.map(([a],j)=>6*a/d[j]);
 const md=(x,p)=>(x%p+p)%p;
 for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++){
   const v=[a,b,c], w=[1,1,1],I=v.filter(j=>j===3).length,D=v.filter(j=>j===4).length;
   if(I&&D)w[v.indexOf(I===1?3:4)]=2;
   const M=v.map((j,k)=>40*w[k]*l[j]**2/C1[j]);
   if(M.some(x=>!Number.isInteger(x)))throw Error('integrality');
   const residues=M.filter((x,k)=>v[k]>=3).map(x=>x%3);
   if(residues.length&&(!residues[0]||residues.some(x=>x!==residues[0])))throw Error('center congruence');
 }
 const F=([a,b,c,d],x)=>((a*x+b)*x+c)*x+d,D=([a,b,c],x)=>(3*a*x+2*b)*x+c;
 for(let g=0;g<5;g++)for(let h=0;h<5;h++){
   if(g===1&&h===1)continue;
   for(const p of [3,5,23,16]){
    const found=new Set();
    for(let x=0;x<p;x++)for(let y=0;y<p;y++){
      const a=md(F(f[g],x),p),b=md(F(f[h],y),p),q=p===16?2:p;
      if((p!==16||a!==b)&&(md(D(f[g],x),q)||md(D(f[h],y),q)))found.add(md(a+b,p));
    }
    if(found.size!==p)throw Error([g,h,p]);
   }
 }
 return true;
};
replay();
```
