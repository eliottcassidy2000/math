# Residue caps force Pollock repairs below the highest eight index totals

2026-12-10. The [maximal-total lattice cap](https://github.com/eliottcassidy2000/math/commit/1e0a37ecd1e72321510dfeaa178ec94f1e2f1263) bounds the number of heights using total \(5C\). A shifted lattice annulus treats every fixed nearby total. Keeping the target residue rather than averaging it gives a stronger combined obstruction.

Write \(F(u)=(u^3-u)/6\) for \(u\ge1\). Among \(5F(C)+D\), \(1\le D\le \lfloor C^2/2\rfloor\), the following fractions **cannot** be represented by five indices using any of the listed highest totals:
\[
\begin{array}{c|c}
\text{all totals excluded for those targets}&\text{fraction at least, up to }o(1)\\ \hline
5C,\,5C-1,\ldots,5C-5 & 0.100\\
5C,\,5C-1,\ldots,5C-6 & 0.026\\
5C,\,5C-1,\ldots,5C-7 & 0.002
\end{array}
\]
These are uniform in \(C\), from only three small primes. For a particular center progression and one residue class of targets in the smaller window \(1\le D\le C^2/8\), at least 3% of that residue class cannot use any of the top **ten** totals. All those targets may still use lower totals; this is not an obstruction to Pollock universality.

## Annulus at a fixed deficit

Let \(r\ge0\) be fixed and write \(u_i=C+d_i\), \(\sum_i d_i=-r\). Put \(K=\frac12\sum_i d_i^2,\ J=\frac16\sum_i d_i^3\). Then
\[
 D=-r(3C^2-1)/6+CK+J.
\]
Since \(d_i\ge-(C-1)\), \(J\ge-(C-1)K/3\), so any tuple in the stated interval has \(K=O_r(C)\), and \(|J|=O_r(C^{3/2})\). For \(xC^2<D\le yC^2\), \(0\le x<y\le1/2\), count tuples in the enclosing annulus
\[
 r/2+x-O_r(C^{-1/2})\ \le\ K/C\
       \le r/2+y+O_r(C^{-1/2}).
\]
The hyperplane is a translate of the zero-sum lattice of covolume \(\sqrt5\). Shifting its center to \((-r/5,\ldots,-r/5)\) changes \(K\) by the fixed offset \(r^2/10\). Thus the ordered annulus volume divided by covolume is \(2\pi^2 C^2[(r/2+y)^2-(r/2+x)^2]/\sqrt5+O_r(C^{3/2})\). Equal-coordinate tuples lie on finitely many proper hyperplanes and cost only \(O_r(C^{3/2})\), so the unordered cap is the preceding expression divided by \(120\), to that error. In particular, without a residue restriction the combined cap divided by window size is
\[
 \frac{\pi^2}{60\sqrt5}\sum_{r=0}^R(r+x+y).
\]
The larger totals \(5C+1\) and above are unavailable in this window: the smallest increment at total \(5C+1\) is \(F(C+1)-F(C)=C(C+1)/2\) by discrete convexity. This also follows when some terms are zero, represented by \(u=1\).

## The finite residue refinement

For a prime \(p\) choose \(L_p=p\) for \(p>3\), \(L_2=4\), \(L_3=9\), so \(F(u)\bmod p\) is periodic with period \(L_p\). Let
\[
 W_{p,C,r}(D)=\frac{p}{L_p^4}
  \#\{(u_i)\bmod L_p:\ \textstyle \sum u_i\equiv5C-r\pmod{L_p},\
        \sum F(u_i)\equiv5F(C)+D\pmod p\}.
\]
The denominator \(L_p^4\) is the number of residues with the required index total. For squarefree \(Q\) the \(L_p\), \(p\mid Q\), are pairwise coprime. Each consistent tuple of residues lifts to one coset of the scaled zero-sum lattice within the exact-sum hyperplane. All such cosets have the same leading annulus volume, with an \(O_{Q,r}(C^{3/2})\) error by fundamental cells. CRT therefore multiplies the surviving fractions \(W_{p,C,r}(D)/p\). After dividing by the number of target values in that residue class modulo \(Q\), the fraction which can use one of the top \(R+1\) totals is at most
\[
 \frac{\pi^2}{60\sqrt5}\sum_{r=0}^R (r+x+y)
        \prod_{p\mid Q}W_{p,C,r}(D)+o(1).
\]
The estimate is an upper cap on distinct targets because every realized target needs an unordered tuple; collisions can only improve it. The error is uniform over the finite residue charts.

For the full window take \(x=0,y=1/2,Q=105\), and upper-bound \(\pi^2/(60\sqrt5)\) by \(74/1000\). For each \(C\bmod315\), sum the positive uncovered fractions over all \(D\bmod105\). The integer replay certifies the stated lower bounds for \(R=5,6,7\). For the top ten take \(x=0,y=1/8,Q=30030\), and restrict \(C\equiv97345\pmod{180180}\) and \(D\equiv19687\pmod{30030}\): the upper bound using \(74/1000\) is strictly below \(97/100\). Thus the lower-total need persists at every center on this progression for a positive fraction of a specified residue class.

## Exact residue replay

The five-fold convolution counts both coordinates simultaneously. In the uniform test the three lower bounds are certified in thousandths; no floating-point comparison is needed.
~~~js
const md=(x,n)=>(x%n+n)%n,F=x=>x*(x*x-1)/6;
function local(p,L){
 let w=Array(L*p).fill(0);w[0]=1;
 for(let i=0;i<5;i++){
  let z=Array(L*p).fill(0);
  for(let s=0;s<L;s++)for(let t=0;t<p;t++)for(let x=0;x<L;x++)
   z[md(s+x,L)*p+md(t+F(x),p)]+=w[s*p+t];
  w=z;
 }
 return (C,D,r)=>BigInt(p*w[md(5*C-r,L)*p+md(5*F(md(C,L))+D,p)]);
}
const info=new Map([2,3,5,7,11,13].map(p=>{
 const L=p===2?4:p===3?9:p;return [p,{L,f:local(p,L)}];
}));
function uniform(P,R,thousandths){
 const L=P.reduce((s,p)=>s*info.get(p).L,1),Q=P.reduce((s,p)=>s*p,1);
 const den=1000n*2n*BigInt(L)**4n;let worst=BigInt(Q)*den,where=0;
 for(let C=0;C<L;C++){let sum=0n;for(let D=0;D<Q;D++){
  let num=0n;for(let r=0;r<=R;r++)num+=BigInt(2*r+1)*P.reduce((w,p)=>w*info.get(p).f(C,D,r),1n);
  const lost=den-74n*num;if(lost>0n)sum+=lost;
 }if(sum<worst){worst=sum;where=C;}}
 if(1000n*worst<=BigInt(thousandths)*BigInt(Q)*den)throw Error("uniform");
 return [where,String(worst),String(BigInt(Q)*den)];
}
function CRT(R){let C=0,M=1;for(const [r,m] of R){while(C%m!==r)C+=M;M*=m;}return [C,M];}
const special=[[2,1,1],[3,1,1],[5,0,2],[7,3,3],[11,6,8],[13,1,5]];
const [C,L]=CRT(special.map(([p,c,d])=>[c,info.get(p).L]));
const [D,Q]=CRT(special.map(([p,c,d])=>[d,p]));
let num=0n;for(let r=0;r<=9;r++)num+=BigInt(8*r+1)*special.reduce((w,[p,c,d])=>w*info.get(p).f(C,D,r),1n);
const den=8000n*BigInt(L)**4n;
if(74n*num*100n>=97n*den)throw Error("selected class");
console.log(uniform([3,5,7],5,100),uniform([3,5,7],6,26),uniform([3,5,7],7,2));
console.log({C,L,D,Q,selected:[String(74n*num),String(den)]});
~~~
