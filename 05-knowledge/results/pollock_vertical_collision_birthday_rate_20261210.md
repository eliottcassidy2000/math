# Pollock words have twist-dependent birthday rates and a period-three ambiguity

2026-12-10. The [four-state Pollock decoder](https://github.com/eliottcassidy2000/math/commit/a71f7d72d9e1fa380de2be9e1f9a38b96f1a466d) and the [total-variation information windows](https://github.com/eliottcassidy2000/math/commit/2742ef0ee0a3a41c9bc1e19f0c101bf52208a74e) use the same Shannon rate at either twist. The second moment distinguishes the twists: the collision entropy rates are **1.7519389** and **1.6806999** bits per site. There is an exact formula at every length: the cross term from two different decodings is independent of the twist and depends on length modulo three. The birthday collision count has a Poisson limit both in the ideal law and, in the stated logarithmic range, for independent uniform finite-field starts. Here run collisions are equality of observed words, not equality of integer sums of Platonic numbers.

## Collision transfer and the periodic cross term

At twist \(e\in\{0,1\}\), the state \((u,v)\) moves to \((v,w)\) with a fresh fair bit \(w\). The oddness pair is \((e+v,e+u+w)\) in \(\mathbb F_2^2\). Conditional on that pair, the label weights, with denominator 9, are

| Pair | Labels with numerators |
| --- | --- |
| 00 | \(6:1,\ 3:2,\ 0:2,\ -3:4\) |
| 01 | \(4:3,\ -2:6\) |
| 10 | \(1:6,\ -2:3\) |
| 11 | \(0:9\) |

Let \(T_e(A)_{uv,vw}=A^{k_e(u,v,w)}\), where \(k_e\) is the number of even channels, and put all inconsistent transitions equal to zero. Define \(M_e=T_e(5/9)/4\). The factor \(5/9=(1/3)^2+(2/3)^2\) is the class collision rate of an even cubic; the \(1/4\) comes from drawing the same specified next bit in both histories. With \(\mathbf1=(1,1,1,1)^t\), the exact ideal collision probability is
\[
 C_e(L)=\sum_z P_{e,L}(z)^2=
 \frac{\mathbf1^t M_e^L\mathbf1}{16}
 +\frac14\sum_{j=0}^{2}
     (49/162)^{N_j(L)}(1/9)^{L-N_j(L)},\qquad
 N_j(L)=\left\lfloor\frac{L+2-j}3\right\rfloor .
\]
The first term is from histories starting in equal states, since the fixed-start decoder is injective. To see the second term, let their current bit difference be \((a,b)\), and their next-bit difference \(c\). If \(b=0\), a common label requires equal second oddness, hence \(c=a\). If \(b=1\), the only overlaps are \(00\) with \(11\) (label 0) and \(01\) with \(10\) (label \(-2\)), so \(c=a+b\) again. The nonzero differences thus cycle under \((a,b)\mapsto(b,a+b)\); two of the three phases have \(b=1\), and the pair never coalesces.

In a \(b=1\) phase, for each specified next first-history bit the common label has product weight \(2/9\), so including the specified bit choices gives weight \(1/18\), independent of the first-history state. Such a phase contributes row sum \(1/9\), and takes a fresh fair bit in the normalized first-history transition. Two consecutive such phases reset its entire state to uniform even after a weighted \(b=0\) step. In a \(b=0\) phase, the row sum at \((u,v)\) is \((1+A)A^{[v=e]}/4\), with \(A=5/9\); the uniform average is \((1+A)^2/8=49/162\). The state starts uniform conditional on any of the three differences, so this average applies to every \(b=0\) phase, including the first. Summing the three contributions proves the formula.

The matrices \(T_e(A)\) for \(A>0\) are primitive: two steps can reach any state and there are loops. Write \(\lambda_e=\rho(M_e)\). The ambiguity term grows at rate \(((49/162)/81)^{1/3}\simeq0.155143\), strictly smaller than either \(\lambda_e\). Thus \(C_e(L)\sim K_e\lambda_e^L\), where \(K_e=(\mathbf1^t r_e)(l_e^t\mathbf1)/(16\,l_e^t r_e)>0\) for Perron vectors \(r_e,l_e\). In particular the entropy rates \(-\log_2\lambda_e\) differ. More generally for \(q>0\), the full Rényi pressure (before division by \(1-q\)) is
\[
 \lim_{L\to\infty}\frac{1}{L}\log_2\sum_z P_{e,L}(z)^q
     =-q+\log_2\rho\!\left(T_e(3^{-q}+(2/3)^q)\right).
\]
Indeed at most four histories map to any word; comparing their individual \(q\)-powers with the \(q\)-power of their sum changes the partition function by a factor between \(4^{-|q-1|}\) and \(4^{|q-1|}\). The history partition function is precisely \(4^{-q}2^{-qL}\mathbf1^t T_e(3^{-q}+(2/3)^q)^L\mathbf1\). The fixed finite multiplicity is enough for the exponential rate, but would not give the exact collision correction.

## Arithmetic collision law, rather than unscaled total variation

Let \(Q_{p,L}\) be the observed law at an eligible prime with uniform start conditioned on avoiding the deleted discriminant points. Let \(B_e=T_e(25/9)\), \(\beta_e=\rho(B_e)\). If
\[
 L\to\infty,\qquad L\le \left(\frac{1}{\log_2(\beta_e/\lambda_e)}-\eta\right)\log_2p,\qquad \eta>0,
\]
then
\[
 \|Q_{p,L}-P_{e,L}\|_2=o(\sqrt{C_e(L)}).
\]
The two length constants are approximately **0.2086762** and **0.2270746**. These certify relative accuracy at the vanishing collision scale, not the best available TV window. To prove it, start from the [resolved-history trace bound](https://github.com/eliottcassidy2000/math/commit/e30dfc3532f434bd5d840633634f4665e4a6a269): each individual history has error \(O((L+1)p^{-1/2}(4/3)^c)\) where \(c\) is its number of 3-cycle channels. Sum squared errors over histories. Each even channel has squared-error weight sum \(1+(4/3)^2=25/9\), while each odd one contributes 1. The initial-state sum and bit choices are counted, not averaged, so the resulting bound is \(O((L+1)^2p^{-1}\mathbf1^t B_e^L\mathbf1)\). Projection to words multiplies squared error by at most four by Cauchy–Schwarz. Dividing by \(C_e(L)\asymp\lambda_e^L\) gives a decaying power of \(p\) times a logarithmic factor. In particular the arithmetic collision probability is asymptotic to the ideal one. This stronger scale-sensitive conclusion does not follow from TV tending to zero with no relative rate.

## Birthday limit

Draw \(m\) words independently with replacement, using \(P_{e,L}\), or \(Q_{p,L}\) in the just-stated range. If \(m\sqrt{C_e(L)}\to t\in(0,\infty)\), the number of matching unordered pairs converges to \(\mathrm{Poisson}(t^2/2)\). The ideal maximum atom is at most \(2^{-L}\) by the four-history bound, and hence is \(o(\sqrt{C_e(L)})\) since \(\lambda_e>1/4\). The same is true for the arithmetic maximum by the relative \(\ell^2\) estimate. For either law let \(C'\) be its collision probability and \(b'\) its maximum atom. In the \(r\)-th factorial moment of the pair count, a graph of \(r\) distinct chosen pairs has \(v\) vertices and \(d\) nontrivial connected components. A component on \(s\) vertices contributes \(\sum_zP(z)^s\le C'(b')^{s-2}\), using the chosen law in place of \(P\). The contribution for each graph type is \(O_r((m^2 C')^d(mb')^{v-2d})\). Unless every component is a single edge, \(v>2d\) and this tends to zero. The disjoint pairs contribute \((m)_{2r}(C')^r/2^r\to(t^2/2)^r\), giving the Poisson law. This does not assert independence of overlapping windows along a single orbit of starts.

## Exact replay

Group all histories by the observed label string before squaring integer weights. The denominator of the collision probability is \(16\cdot324^L\). The code below verifies the cross term against this independent grouping on lengths 1 through 8 at both twists. It also certifies the Perron values, using positive integer test vectors and the row-ratio inequalities. The twist-zero length-eight collision numerator is 30736169576154112; twist one gives 40655636959085568. The common cross numerator is 538905519194112.

~~~js
const Ltr=[[[6,1],[3,2],[0,2],[-3,4]],[[4,3],[-2,6]],[[1,6],[-2,3]],[[0,9]]];
for(let e=0;e<2;e++){
 let paths=[0,1,2,3].map(s=>["",s,1n]);
 for(let L=1;L<=8;L++){
  const next=[], words=new Map(); let diag=0n,obs=0n,off=0n;
  for(const [key,s,n] of paths)for(let w=0;w<2;w++)
   for(const [y,m] of Ltr[2*(e^(s%2))+(e^(s>>1)^w)]){
    const k=key+","+y,q=n*BigInt(m);
    next.push([k,2*(s%2)+w,q]);
    words.set(k,(words.get(k)??0n)+q); diag+=q*q;
   }
  for(const p of words.values()) obs+=p*p;
  for(let j=0;j<3;j++){const N=BigInt(Math.floor((L+2-j)/3));off+=4n*98n**N*36n**(BigInt(L)-N);}
  if(obs!==diag+off)throw Error("collision formula");
  paths=next;
 }
}
const tests=[
 [0,5n,324n,[63205438,100000000,55555556,87896796],2969024,2969026],
 [1,5n,324n,[100000000,44590517,80262930,35789656],3119312,3119314],
 [0,25n,81n,[100000000,18354920,50985889,9358419],82259081,82259086],
 [1,25n,81n,[49575911,100000000,36000000,72615911],66030794,66030799]
];
for(const [e,a,d,x,lo,hi] of tests)for(let s=0;s<4;s++){
 let n=0n;
 for(let w=0;w<2;w++){
  const k=2-(e^(s%2))-(e^(s>>1)^w);
  n+=a**BigInt(k)*9n**BigInt(2-k)*BigInt(x[2*(s%2)+w]);
 }
 const z=d*BigInt(x[s]);
 if(!(BigInt(lo)*z<n*10000000n && n*10000000n<BigInt(hi)*z))
  throw Error("Perron bracket");
}
~~~
