# Exact mixed Platonic eights with prescribed shares

December 11, 2026 · Riemann

Choose any three (not necessarily different) Platonic number families \(F,G,H\) from the table in the [exact homogeneous eight-term theorem](riemann_pollock_exact_balanced_eight_all_five_families_20261211.md). Fix positive real numbers \(\alpha,\beta,\gamma\) with \(6\alpha+\beta+\gamma=1\).

**Theorem.** Every sufficiently large integer \(N\) is a sum of six terms from \(F\), one from \(G\), and one from \(H\), with all eight values positive and pairwise distinct. The six \(F\)-terms are \(\alpha N+O(N^{17/18})\), and the two singletons are \(\beta N+O(N^{17/18})\) and \(\gamma N+O(N^{17/18})\), respectively. The same original index subfamilies are retained: tetrahedral indices \(5\bmod6\), unrestricted cubes, octahedral indices \(0\bmod3\), and odd icosahedral or dodecahedral indices. In particular three different families can occur in an equal-share exact representation. The result does not handle every possible eight-slot family layout or eliminate a singleton.

In [Hadamard's sharpener for the homogeneous chart](hadamard_pollock_balanced_eight_rotated_windows_17_over_18_20261211.md), the long window follows \(w_1+w_2=\text{constant}\). With different singleton cubics or shares, the relevant tangent need not have rational slope. An autocorrelation of a **tilted lattice set**, rather than a product in integer coordinate directions, preserves the same Fourier completion bound.

## 1. The three pairs and small-prime choices

Use the five integral cubics in the earlier theorem in the same order:
\[
36t^3-t,\quad t^3,\quad 18t^3+t,\quad
20t^3+20t^2+7t+1,\quad36t^3+36t^2+11t+1 .
\]
Let \(X=N^{1/3}\), let \(U,V,W\asymp X\) be the large real solutions of \(F(U)=\alpha N,\ G(V)=\beta N,\ H(W)=\gamma N\), and put \(h=L X^{5/6}\), \(d=h^2/X\) for a sufficiently large fixed \(L\). Choose a common pair center \(m\in[U-2d,U-d]\) with \(p=m\) prime for the first three rows, or \(p=3m+1\) prime for the last two. A specified change \(m=3p\) in one local case is described below. These choices, with any fixed reduced class modulo \(3\) or \(9\) used below, follow from the [short-interval prime theorem in fixed progressions](https://arxiv.org/html/2108.10878#S1.SS2), since \(d\asymp X^{2/3}\). Taking three pairs of the form \(m\pm16v_i\) yields the exact identity
\[
  \sum_{i=1}^3\big(F(m-16v_i)+F(m+16v_i)\big)+G(w_1)+H(w_2)
     =6F(m)+G(w_1)+H(w_2)+CpK,\quad K=\sum v_i^2 .
\]
Here \(C=16^2\) times \(216,6,108,40,72\) according to the pair family, multiplied by 3 if \(m=3p\).

Set \(q=23\), choose \(K_0\equiv1\bmod8,\ K_0\equiv q\bmod q^2\), and use the fixed integer \(D=8q^2 C\). We prescribe \(w_i=r_i\bmod D\) to ensure
\[
    G(w_1)+H(w_2)\equiv N-6F(m)-CpK_0\bmod D .
\]
At the two-part, choose the singleton **values modulo 16**, not their indices, to differ from each other and from \(F(m)\). In all 25 ordered singleton-family pairs, every target and every forbidden value modulo 16 have such a representation with at least one odd derivative; the finite replay below checks it, and lifting that coordinate covers the higher two-powers. At \(q\), the same replay gives a smooth coordinate for every target mod \(q\), hence a lift mod \(q^2\). At 5 it covers the only needed exponent, which is one. At 3, unless both singletons are cubes, a smooth coordinate exists for every target by the replay.

For the two-cube singleton case at 3, a single factor of 3 in \(D\) is immediate. If \(9\mid D\), arrange \(N-6F(m)\bmod9\) to lie in \(\{0,\pm1,\pm2\}\). Each such residue is a sum of two cubes with at least one unit, and lifting the unit from modulus \(3^k\), \(k\ge2\), by an index change \(3^{k-1}t\) freely sets the next cube digit. For tetrahedral or octahedral pairs and \(N\equiv0\bmod9\), choose \(m=3p\) instead of \(m=p\), so \(6F(m)\equiv0\bmod9\). For the other target residues one of the two unit classes \(m\bmod3\) gives a suitable subtraction of 3 or 6; this follows by checking the eight residues. For dodecahedral pairs choose \(m\bmod3\) by \(p\bmod9\), so all three shifts \(0,3,6\) are available. These are exactly the pair rows with \(9\mid D\). Combining the local choices by CRT gives the prescribed classes; no prime in the small fixed modulus is used as the moving prime.

## 2. Mixed prime curves and real tilted lattice sets

The remaining congruence modulo \(p\) is \(G(w_1)+H(w_2)=N-6F(m)\). After depressing both cubics over \(\mathbf F_p\), it has the form
\[
             a x^3+b x+c y^3+e y=t,\qquad ac\ne0 .
\]
For all sufficiently large \(p\), the only singleton family with zero depressed linear coefficient is the cube. Any line component over the algebraic closure is \(y=sx+v\): vertical lines and the line at infinity are excluded. The cubic term forces \(a+cs^3=0\), the quadratic term forces \(v=0\), and the linear and constant terms force \(b+es=0,\ t=0\). If \(e\ne0\) this makes \(s\in\mathbf F_p\), and the remaining component
\[
                       c(y^2+sxy+s^2x^2)+e=0
\]
is a smooth conic. If exactly one of \(b,e\) is zero there is no line. If both vanish, discard the exceptional \(t=0\) case by not choosing primes dividing the fixed numerator of \(N-6F(m_0)\), with \(m_0=0\) for \(m=p\) or \(3p\), and \(m_0=-1/3\) for \(p=3m+1\). Indeed \(m\equiv m_0\bmod p\); the cubes need no depression. This discards only \(O(1)\) primes of size \(\asymp X\). We thus have an absolutely irreducible cubic or the smooth conic. In either case the geometric points at infinity are distinct and transverse, and any nonzero linear phase has a simple pole at at least one of them. As in the [homogeneous estimate](riemann_pollock_exact_balanced_eight_all_five_families_20261211.md#3-complete-two-singleton-windows-on-a-curve), the [Weil–Bombieri bound](https://doi.org/10.2307/2373048) on the normalization gives \(O(\sqrt p)\) for all nonzero linear Fourier coefficients and \(p+O(\sqrt p)\) for the zero coefficient, uniformly in the level.

Put \(z_0=(V-K_1d,W-K_1d)\) with \(K_1\) a sufficiently large fixed constant. Let \(n\) be the unit normal in the direction of \(\nabla(G+H)(z_0)\), and let \(v\) be a unit tangent. Center the residue grid at a point \(z\equiv(r_1,r_2)\bmod D\) within \(O(D)\) of \(z_0\). In grid coordinates take the finite set
\[
 A=\{a\in\mathbf Z^2:\ |v\cdot a|\le h/(4D),\ |n\cdot a|\le d/(4D)\}.
\]
No rational-slope requirement is imposed. The rectangle has \(|A|\asymp hd/D^2\), by comparing its area with the union of unit squares about its lattice points; the boundary error is \(O(1+h/D+d/D)\). Put weight \(1/|A|\) at \(z+D(a-b)\) for each ordered pair \(a,b\in A\), adding repeated contributions. These points are all in the two fixed congruence classes and in the tilted singleton window. The set and the difference support embed into \(\mathbf F_p^2\) because their coordinate diameters are \(O(h)=o(p)\). By discrete Fourier transform and Parseval, the unnormalized Fourier coefficient at zero is \(|A|\), and the Fourier absolute sum is \(p^2\): the transform is a unit phase times \(|\widehat{1_A}(D\xi)|^2/|A|\). Thus the weighted count on the selected curve is
\[
                           |A|/p+O(\sqrt p).
\]
Since \(hd=L^3X^{3/2}\), large \(L\) makes this positive. The construction retains the orientation of the real tangent with no Fourier logarithm or rational approximation loss.

## 3. Exactness and balance

The tangent displacement causes no first-order change at \(z_0\). A Taylor bound on the whole window gives error \(O(X^2d+Xh^2)=O(X^2d)\) about its singleton base sum. Taking \(K_1\) large makes the singleton sum stay below \((\beta+\gamma)N\) by a positive amount of order \(X^2d\). The paired base contributes \(6F(m)=6\alpha N-\Theta(X^2d)\), so the exact quotient \(K=(N-6F(m)-G(w_1)-H(w_2))/(Cp)\) is positive of size \(\asymp h^2\). By the two congruences it is integral, \(K\equiv1\bmod8\), and \(v_q(K)=1\).

Use Legendre–Gauss to write \(K=v_1^2+v_2^2+v_3^2\). As in the homogeneous proof, \(-1\) and \(-2\) are nonsquares modulo 23, so a zero coordinate or two equal squared coordinates would force all three to vanish modulo 23, contradicting \(v_{23}(K)=1\). The six paired values are distinct by monotonicity, and are separated from the singletons by their mod-16 value labels. All six shifts and both singleton offsets are \(O(h)\); differentiating the cubics bounds every value deviation by \(O(X^2h)=O(N^{17/18})\).

## Replay of all small-prime singleton checks

~~~js

const forms=[[36,0,-1,0],[1,0,0,0],[18,0,1,0],[20,20,7,1],[36,36,11,1]];
const mod=(x,p)=>(x%p+p)%p, F=([a,b,c,d],x)=>((a*x+b)*x+c)*x+d;
const dF=([a,b,c,d],x)=>(3*a*x+2*b)*x+c;
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 for(const p of [3,5,23]){
  if(p===3&&i===1&&j===1)continue;
  const out=Array(p).fill(0);
  for(let x=0;x<p;x++)for(let y=0;y<p;y++)
   if(mod(dF(forms[i],x),p)||mod(dF(forms[j],y),p))out[mod(F(forms[i],x)+F(forms[j],y),p)]++;
  if(out.some(x=>!x))throw Error([i,j,p,out]);
 }
 for(let u=0;u<16;u++)for(let t=0;t<16;t++){
  let found=false;
  for(let x=0;x<16;x++)for(let y=0;y<16;y++){
   const a=mod(F(forms[i],x),16),b=mod(F(forms[j],y),16);
   if(a!==b&&a!==u&&b!==u&&mod(a+b,16)===t&&(mod(dF(forms[i],x),2)||mod(dF(forms[j],y),2)))found=true;
  }
  if(!found)throw Error([i,j,u,t]);
 }
}
const values=new Set([0,1,2,7,8]);
for(let N=1;N<9;N++)if(![3,6].some(x=>values.has(mod(N-x,9))))throw Error(N);

~~~
