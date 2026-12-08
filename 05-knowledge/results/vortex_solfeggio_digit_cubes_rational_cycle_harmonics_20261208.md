# A cyclic difference from the digit-cube words to a rational three-cycle

December 8, 2026. Exact Fourier, modular and acoustic readings. “Vortex” here means the mod‑9 diagram of doubling; the named tone list is used as data, not as a claim about healing or historical pitch.

## 1. The missing operation is difference, not another multiplication table

The [marked prism](https://github.com/eliottcassidy2000/math/blob/1b148c4cd4a7ad0d8b472580130cc6e6512d4d82/05-knowledge/results/nine_chord_prism_mod9_digit_cycles_square_sum_fold_20261208.md) displays two complementary digit-cube residue words, \(A=(1,7,7), B=(7,1,1)\bmod9\). Take those integer representatives and put \(D x_i=x_i-x_{i-1}\) (cyclic indices). Then exactly
\[
 DA=(-6,6,0),\quad DB=(6,-6,0),\qquad
 DA-\mathbf 1=(-7,5,-1),\quad DB-\mathbf 1=(5,-7,-1).
\]
The first triple is the forward orbit of \(g(x)=(x^2-29)/4\), the usual \(z^2-29/16\) chart scaled by four (see [Poonen](https://arxiv.org/abs/math/9512217)). The second is the same orbit with reverse order, a rotation of \((-1,5,-7)\). This is a relation on **marked residue words**, not an equality of digit-cube and quadratic maps on all integers. It also explains why pointwise “same orbit” tests missed a distinction: the pair of equal entries in each input word becomes a zero seam after taking a difference, and the complement changes the traversal sign.

Put \(\omega=e^{2\pi i/3}\) and read a word with the first Fourier coefficient \(\sum_i x_i\omega^i\). The two input values are \(-6,+6\) and \(D\) multiplies each by \(1-\omega\). That is a \(-30^\circ\) phase and a \(\sqrt3\) gain, the same norm-three Eisenstein factor as \(1+2\omega\) up to a unit. On the centered integer plane, \(D^2=-3S\), where \(Sx_i=x_{i-1}\); this follows from \(I+S+S^2=0\) there. The determinant of \(D\) on the centered plane is 3. This gives an actual index-three operation on the harmonic coordinates, not merely a shared number.

## 2. Why the “3,6,9 vortex” is two actions, not one

Doubling mod 9 acts on units by \(1,2,4,8,7,5\) and on multiples of 3 by the swap \(3\leftrightarrow6\) with 0 fixed. This is the pattern advertised in the [Rodin diagram](https://www.freedomsphoenix.com/Uploads/129/Media/INTRODUCTION_AND_SUMMARY_OF_THE_RODIN_COIL_AND_VORTEX_BASED_MATHMATICS_.pdf), independent of its other claims. The centered rational return instead gives **the three-cycle \(3\to6\to0\to3\)**, translation \(T:y\mapsto y+3\). Indeed with \(y=x+1\),
\[
 G(y)=g(y-1)+1=(y^2-2y-24)/4,
 \qquad G(y)=y+3\bmod9\quad(3\mid y).
\]
If \(U(y)=2y\), then \(UTU^{-1}=T^{-1}\). On this three-state sector they generate \(S_3\), and on all of \(\mathbb Z/9\) the resulting affine group is \(C_3\times S_3\): \(U^2\) is the central order-three factor and \(U^3,T\) generate \(S_3\). The names “9” and “0” denote the same residue here. A repeated word \(1,7,7\) cannot be the exact orbit of any single state-only map on residues, since the two occurrences of 7 have different next residues; \(D\) was useful because it reads pairs and remembers phase.

**Complete refinement on this sector.** The multiplier of \(G^3\) along the exact three-cycle is \(35/8\). The quadratic coefficients of the return in coordinates centered respectively at \(y=-6,6,0\) are \(1107/64,-297/64,-81/64\), all divisible by \(3^3\) in \(\mathbb Z_3\), by composing the three quadratic Taylor polynomials. After setting \(y=y_*+9z\), the three return charts all have the form
\[
 z\longmapsto z+27z\,u(z),\qquad u(z)\equiv 1/8\bmod3
\]
as integral polynomials. For a polynomial \(F(z)=z+3^a h(z)\) fixing 0 with \(a\ge2\), three compositions give \(F^3(z)=z+3^{a+1}\widetilde h(z)\) with \(\widetilde h\equiv h\bmod3\) coefficientwise, by expanding the compositions modulo \(3^{a+2}\). Iterating this, and treating further powers coprime to 3 by the same expansion, gives \(v_3(G^{3m}(y)-y)=v_3(y-y_*)+3+v_3(m)\) for \(y\ne y_*\) in its mod-9 phase ball.

Consequently modulo \(3^a\) on multiples of 3 there are \(3^{\min(a-2,3)}\) three-cycles for \(a\ge2\). For \(a\ge6\) there are also **18 cycles of each length** \(9,27,\ldots,3^{a-4}\). Indeed, in each of the three phase balls the number of residues at distance valuation \(s\) from its exact point is \(2\cdot3^{a-s-1}\); their cycle length is \(3^{a-s-2}\) for \(2\le s\le a-4\). This is the full census on that invariant sector, not an assertion about all rational or 3-adic points.

## 3. The named tone grid has two rotations, but only one controls its exact zeros

The [commonly circulated nine-tone Solfeggio list](https://s3-eu-west-1.amazonaws.com/pfigshare-u-files/22896329/The_Book_of_528_eEdition.pdf#page=385) can be arranged as
\[
 \begin{pmatrix}
174&285&396\\
417&528&639\\
741&852&963
\end{pmatrix}.
\]
Rows advance by 111 Hz, hence by \(+3\bmod9\); every row reads \(3,6,0\). Columns are cyclic right rotations of the decimal digits (e.g. \(174\to417\to741\)), preserving the residue. Thus rotation of the row and rotation of the column are separate commuting order-three operations, giving a literal free \(C_3\times C_3\) chart like the [nine-orbits in the marked 1009 construction](https://github.com/eliottcassidy2000/math/blob/d43e3f9dd139013d75044d82bd2e086635b9e31b/05-knowledge/results/marked_1009_two_order_three_actions_20261208.md). The row-rotation address isn't a second acoustic translation with equally spaced shifts.

For nine equal-amplitude tones started in phase, take the complex sum of both quadratures. The exact signal factors as
\[
 \left(1+e^{2\pi i111t}+e^{2\pi i222t}\right)
 e^{2\pi i174t}\left(1+u^3+u^7\right),\qquad u=e^{2\pi i81t}.
\]
The first factor cancels when \(111t\equiv 1/3,2/3\bmod1\), first at \(t=1/333\) seconds. The second parenthetical factor **never vanishes** on the unit circle: three unit vectors sum to zero only if the other two are the two conjugate primitive cube roots, whereas \(u^3=\omega^{\pm1}\), \(u^7=\omega^{\mp1}\) would give two different values on raising them to \(u^{21}\). Thus the rows have an exact joint cancellation that the digit-rotation columns do not, despite both forming perfect abstract three-cycles. This is an ordinary interference identity for that choice of amplitudes and starting phases, not a special acoustic or medical property of decimal digit roots.

## JavaScript replay

```js
const ok=b=>{if(!b)throw Error("replay failed");};
const Di=x=>x.map((y,i)=>y-x[(i+2)%3]);
eq(Di([1,7,7]),[-6,6,0]);eq(Di([7,1,1]),[6,-6,0]);
function eq(a,b){ok(a.join()===b.join());}
const g=x=>(x*x-29)/4;eq([-7,5,-1].map(g),[5,-1,-7]);
const y=[-7,5,-1,-7,5];
const q=[];
for(let i=0;i<3;i++){
 const [a,b,d]=y.slice(i,i+3).map(x=>x/2);
 q.push(64*(d*b/4+d*a*a/4+(b*a)**2/4));
}
eq(q,[1107,-297,-81]);
for(let s=2;s<=9;s++){
 const m=3**s,I=(m%4===1?3*m+1:m+1)/4,seen=new Set(),C={};
 const G=y=>((y*y-2*y-24)*I%m+m)%m;
 for(let i=0;i<m;i+=3)if(!seen.has(i)){
  let n=0,x=i;while(!seen.has(x)){seen.add(x);x=G(x);n++;}
  ok(x===i);C[n]=(C[n]??0)+1;
 }
 ok(C[3]===3**Math.min(s-2,3));
 for(let k=2;k<=s-4;k++)ok(C[3**k]===18);
 ok(Object.values(C).reduce((v,w,i)=>v+Number(Object.keys(C)[i])*w,0)===m/3);
}
console.log("cyclic differences, Taylor coefficients, and lifted orbit census verified");
```
