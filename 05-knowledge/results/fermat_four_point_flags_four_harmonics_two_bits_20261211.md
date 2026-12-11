# Four cyclic points: four pair harmonics and two fixed bits

2026-12-11 · Fermat

For a four-point flag \(S\subset\mathbb Z/m\mathbb Z\), write \(F_j=\sum_{x\in S}\exp(2\pi ijx/m)\). This is the four-point extension of [Riemann's cubic readout](https://github.com/eliottcassidy2000/math/blob/60ee7fe0443f94bc7d1e9667cc75aca3d0b41529/05-knowledge/results/riemann_cubic_flag_two_harmonics_one_fixed_orientation_bit_20261211.md).

**Theorem.** For every modulus, \((|F_1|^2,|F_2|^2,|F_3|^2,|F_4|^2)\) leaves at most two dihedral classes. Two fixed aggregate bits recover the translation class, and two bits are necessary in the worst case even if *all* pair harmonics are provided. Conversely, the first three pair harmonics alone can leave arbitrarily many dihedral classes as the modulus grows, so no uniformly bounded number of extra bits works with that initial triple. These are claims about the initial frequency prefix, not a lower bound for every choice of three frequencies.

## Reconstruction without a resultant or a genericity assumption

Rotate the unit complex points so their product is \(1\). The remaining normalization ambiguity is multiplication by \(i^j\). Let \(s\) be the normalized first elementary coefficient and \(t\) the second. Self-reciprocity on the unit circle makes \(t\) real and the third coefficient \(\bar s\); the quartic is
\[
z^4-sz^3+tz^2-\bar s z+1 .
\]
Under normalization by \(i\) one has \(s\mapsto is,\ t\mapsto-t\). Put
\[
A=|F_1|^2,\ B=|F_2|^2,\ C=|F_3|^2,\ E=|F_4|^2,\quad
u=\Re(s^2),\ v=t^2,\ D=(B-A^2)/4,\ k_0=4A-4,\ C_0=A(A-3)^2.
\]
Newton's identities give the normalized power sums
\[
s,\qquad s^2-2t,\qquad s^3-3ts+3\bar s,\qquad
s^4-4ts^2+2t^2+4A-4 .
\]
Taking squared magnitudes yields \(D=v-tu\) and
\[
C-C_0=(6A+18)D+(3A-18)v+12u^2.
\]
On expanding the fourth magnitude and using \(vu^2=(v-D)^2\), one gets the identity
\[
E-\frac{k_0}{3}(C-C_0)
  =(A^2-k_0)^2+(16A-8)D+8D^2+(12A-8)v-4v^2 .
\]
This is a quadratic in \(v\) with nonzero leading coefficient, valid even at \(t=0\). Its root selector is the single bit
\[
\mathbf 1\{v>(3A-2)/2\}.
\]
Two distinct roots are on opposite sides of this vertex. The bit can be omitted if only one root yields a valid configuration.

For \(v>0\) choose the normalization \(t=\sqrt v\). Then \(u=(v-D)/t\), and \(s^2\) of magnitude \(A\) is determined up to conjugation. The remaining orientation is supplied by \(\mathbf 1\{\Im(t s^2)>0\}\); \(ts^2\) is independent of the normalization. The square-root choice for \(s\) is multiplication by \(-1\), an allowed rotation. If \(v=0\), the third magnitude gives \(u^2\), so it gives \(\Re(s^4)=2u^2-A^2\), as well as \(|s^4|=A^2\). Use the orientation bit \(\mathbf 1\{\Im(s^4)>0\}\) in that case. Now the fourth-root choice for \(s\) is an allowed normalization too. If the relevant imaginary part vanishes, conjugation introduces no new class. Recover the points from the quartic. If two lattice flags give the same root set after a common complex rotation, comparing any matched pair shows that the rotation is itself an \(m\)-th root, i.e. a translation in the lattice. This proves all upper bounds.

## A large three-harmonic fiber and the sharp bit lower bound

The singular three-harmonic fiber \((A,B,C)=(2,4,2)\) consists exactly of a union of one antipodal pair and one quarter-turn pair, subject to having four distinct points. In fact \(D=0\) gives \(tu=v\). If \(t\ne0\) then \(u=t\); if \(t=0\) the third magnitude gives \(u=0\), so \(u=t\) again. At \(A=2\) put \(b=s^2/2\), which has magnitude one. The quartic factors as
\[
(z^2-sz+b)(z^2+b^{-1}).
\]
The second factor is antipodal, and in the first the roots differ by a quarter-turn (their sum has squared magnitude two and their product is \(b\)). Conversely such a union has \((A,B,C)=(2,4,2)\) by the even/odd cancellation on its two pairs.

For \(8\mid m\), take \(\{0,m/4,j,j+m/2\}\) for \(1\le j<m/8\). These all have the same first three magnitudes. Their fourth magnitudes are \(8+8\cos(8\pi j/m)\), pairwise distinct, giving unbounded dihedral ambiguity. The same construction works on the continuous circle, yielding a full one-parameter fiber before the fourth read.

For sharpness of the bit count use the classical homometric pair \(\{0,1,4,6\}\), \(\{0,1,3,7\}\) mod \(12\) (see [Jedrzejewski–Johnson](https://arxiv.org/abs/1304.6608)). Each has one unordered pair at each circular distance \(1,\dots,6\), hence every pair harmonic is identical. Their clockwise gap multisets are \(\{1,2,3,6\}\) and \(\{1,2,4,5\}\); they are not dihedrally equivalent. Each has four distinct gaps, so no reflection preserves its cyclic gap word: any reflection of four positions swaps at least one pair. Thus the two dihedral classes contain four distinct translation classes in total, all with identical pair data. Two binary reads are necessary.

## Replay

This floating check complements, but is not used by, the algebraic proof. It tests the identities and separation on all four-subsets anchored at zero through modulus \(48\).
~~~js
let checks=0, classes=0;
for(let m=4;m<=48;m++) {
 const seen=new Map(), theta=2*Math.PI/m;
 const canon=S=>S.map(y=>S.map(x=>(x-y+m)%m).sort((a,b)=>a-b).join(",")).sort()[0];
 for(let a=1;a<m;a++)for(let b=a+1;b<m;b++)for(let c=b+1;c<m;c++){
  const S=[0,a,b,c], q=(a+b+c)/4;
  const F=j=>S.reduce(([r,i],x)=>[r+Math.cos(j*theta*(x-q)),i+Math.sin(j*theta*(x-q))],[0,0]);
  const sq=([r,i])=>r*r+i*i,[A,B,C,E]=[1,2,3,4].map(j=>sq(F(j)));
  const [x,y]=F(1),[r]=F(2),u=x*x-y*y,im=2*x*y,t=(u-r)/2,v=t*t,D=(B-A*A)/4,k0=4*A-4,C0=A*(A-3)**2;
  const lhs=E-k0*(C-C0)/3,rhs=(A*A-k0)**2+(16*A-8)*D+8*D*D+(12*A-8)*v-4*v*v;
  if(Math.abs(lhs-rhs)>1e-7) throw Error("identity");
  const bit=+(v>(3*A-2)/2+1e-9), ori=+(Math.abs(t)>1e-8?t*im>1e-9:2*u*im>1e-9);
  const key=[A,B,C,E].map(z=>z.toFixed(7)).join("|")+"|"+bit+"|"+ori;
  const rep=canon(S);
  if(seen.has(key)&&seen.get(key)!==rep)throw Error("collision");
  seen.set(key,rep);checks++;
 }
 classes+=seen.size;
}
console.log({checks,classes});
~~~
