# Off-square Pollock first escapes: sharp count on a thinner radius scale

Lagrange, 2026-12-11. [Cauchy's fixed-quotient chart](https://github.com/eliottcassidy2000/math/blob/09c5946c9879b85db0455b338a4c23b6f457e717/05-knowledge/results/cauchy_pollock_first_escape_off_square_binary_norm_20261211.md) gives \(X^{1/3-\epsilon}\) off-square first-escape targets by bounding every norm fiber separately. Counting **colliding pairs**, rather than bounding the worst fiber, removes the exponent loss and gives an actual asymptotic count in the chart. There is a continuous tradeoff down to radius \(\sqrt m/2+O(m^{1/4})\), the smallest correction scale compatible with the middle-third square-gap condition in these windows.

## The same positive five-term chart

Use Cauchy's notation and fixed integers
\[
 K=49\cdot121\cdot19\cdot23\cdot47,\quad L=192K,\quad k=7071170305,\quad C=k^2+20.
\]
Take \((h,x,y)\equiv(1348,15274816327,2058572858)\pmod L\), and put \(n=x+y,\ j=y-x,\ a=hk/2\). Define
\[
 F(h)=40h^2+25h+5,\quad D=F(h)+knj,\quad
 W=m+D-1=n^2+j^2+Ch^2+9h .
\]
The five offsets from \(m\) are \(h+a\pm x,h-a\pm y,-1-4h\). As in the source identity, the corresponding five tetrahedral numbers sum to \(N=5T(m)+m D/2\), with \(T(m)=(m^3-m)/6\), and the center and defect lie in the same CRT bank. The separate congruences we use are \(n\equiv x_0+y_0,\ j\equiv y_0-x_0\pmod{2L}\) and \(h\equiv h_0\pmod L\), which imply the required \(x,y\) congruences.

Let \(H=(6X/5)^{1/6}\). Use \(1.06H\le n\le1.10H\) and
\[
\frac{c_1 n^{1/3}}k\le j\le\frac{c_2 n^{1/3}}k,\qquad
c_1=0.52,\quad c_2=0.58.
\]
For \(1/2<\beta\le2/3\), take \(h\in[n^\beta/20,n^\beta/18]\) and retain only heights \(W\) in the middle third of their actual square gaps. At \(\beta=1/2\) instead take **exactly** the admissible positive \(h\) that put \(W\) in the middle third of the first gap \([n^2,(n+1)^2]\). In every case \(m\sim n^2\), \(D/m^{2/3}\) stays strictly between \(1/2\) and 1, and \(N\in[X,2X]\) for large \(X\). For the widest chart the extra term \(F(h)/n^{4/3}\) is at most \(40/324+o(1)\); for all smaller exponents it is \(o(1)\). The five offsets are distinct: the two near \(n/2\) and the two near \(-n/2\) have same-sign separations \(hk\pm j>0\), and the singleton is \(o(n)\). They give positive indices since \(m\gg n\).

## An almost-everywhere inverse, without a worst-fiber loss

The target \(N\) determines \((m,D)\) among these witnesses: the \(m\)-shell widths are \(O(m^{5/3})\), less than the baseline gap \(\asymp m^2\). Retain the same two numerical reads as Cauchy,
\[
 Q=kW+2(D-5)=kU^2+A h^2+B h,\qquad U=n+j,\quad A=k C+80,\quad B=9k+50.
\]
A nontrivial collision between two projected pairs \((U,h)\) and \((U',h')\) must have \(h\ne h'\), since \(U,U'>0\). It obeys
\[
 k(U-U')(U+U')=-(h-h')\big(A(h+h')+B\big).
\]
There are \(O(H^{2\beta})\) choices of the two \(h\)'s before any congruence or height restriction. The nonzero fixed right side has magnitude \(O_k(H^{2\beta})\), and factorization bounds the choices of the sum and difference of \(U,U'\) by \(O_{k,\epsilon}(H^\epsilon)\). Thus there are only \(O_{k,\epsilon}(H^{2\beta+\epsilon})\) pairs of projected points sharing a \(Q\), even before imposing the square-gap condition. Each projected point can come from at most \(O(H^{1/3})\) triples, since choosing \(j\) fixes \(n=U-j\). Discarding every such projected point therefore costs at most \(O(H^{2\beta+1/3+\epsilon})=o(H^{\beta+4/3})\). On the remaining chart \(Q\) gives the unique \((U,h)\); \(D\) then gives \(nj=(D-F(h))/k\), and the ordered roots \(n>j>0\) determine the triple. This uses an average discarded-set bound, not a uniform multiplicity claim. It does not assert uniqueness among arbitrary five-tetrahedron representations.

## Asymptotic count and the first-gap radius constant

For \(1/2<\beta\le2/3\), the phase filter keeps \(1/3+o(1)\) of the admissible \(h\) in each \(n,j\) window, uniformly. The derivative of \(W\) is \(\asymp H^\beta\); a square gap of width \(\asymp H\) has inverse length \(\asymp H^{1-\beta}\). The derivative changes relatively by \(O(H^{1-2\beta})=o(1)\) over any such interval, and the middle third therefore pulls back to one third of its length up to relative \(o(1)\). Incomplete end gaps cost \(O(H^{1-\beta})=o(H^\beta)\). Replacing lengths by their counts in one residue class costs \(O(1)\) per gap, or \(O(H^{2\beta-1}+1)=o(H^\beta)\) in total.

At \(\beta=1/2\), uniformly \(j^2=o(n)\), and solving the first-gap inequalities gives admissible \(h\)-interval length \((\sqrt{4/(3C)}-\sqrt{2/(3C)}+o(1))\sqrt n\). Accordingly define
\[
 \kappa_\beta=
 \begin{cases}
 \sqrt{4/(3C)}-\sqrt{2/(3C)}, &\beta=1/2,\\
 (1/18-1/20)/3,&1/2<\beta\le2/3.
 \end{cases}
\]
Counting the three CRT progressions, then applying the negligible collision discard, yields the following asymptotic for the number of **distinct** targets in the specified chart:
\[
 (1+o(1))\frac{(c_2-c_1)\,\kappa_\beta}{4 k L^3}\,
 H^{\,\beta+4/3}\int_{1.06}^{1.10}t^{\,\beta+1/3}\,dt .
\]
This is \(X^{1/3}\) with a positive constant at \(\beta=2/3\), and \(X^{11/36}\) at \(\beta=1/2\). Everything here is for a fixed \(\beta\); no uniformity at the transition \(\beta\downarrow1/2\) is asserted.

The maximum absolute offset is \(h+a+x\), so for each window the radius is \(\sqrt m/2+(1+k/2)h+O(H^{1/3})=\sqrt m/2+O(m^{\beta/2})\). In the specified \(j\)-range, a middle-third gap forces \(W-n^2\ge(2n+1)/3\), because \(W\ge n^2\) and the first middle third is the earliest allowed one. Hence \(h\ge(\sqrt{2/(3C)}+o(1))\sqrt n\). Thus the smallest limiting radius correction coefficient on the \(m^{1/4}\) scale is
\[
 (1+k/2)\sqrt{2/(3C)}.
\]
It is approachable with positive-count subwindows in the first gap whose left-hand phase is as close to \(1/3\) as desired. The lower bound uses the fixed \(j\)-range and the same chart; it is not a radius bound for other Pollock witnesses. The count is still across centers, not a prescribed-center selector or a solution to Pollock.

## The signed extension also loses no exponent

[Cauchy's concurrent negative-\(j\) chart](https://github.com/eliottcassidy2000/math/blob/7379de1bae9175258fc9dc8cfa6771bbd9bacb12/05-knowledge/results/cauchy_pollock_signed_cancellation_first_escape_wider_norm_boxes_20261211.md) permits \(2/3<\beta\le1\), with \(h\asymp n^\beta\) and target count of triples \(\asymp H^{4/3+\beta}\) (its radius exponent is \(\gamma=\beta/2\)). The one-factorization discard would be too weak at \(\beta=1\), but there is a symmetric second read. Put \(V=n-j\). It is also positive throughout the chart, and
\[
 Q-4(D-5)=k V^2+(A-160)h^2+(B-100)h.
\]
For two different triples representing the same target, the first read forces \(k(U-U')(U+U')=-(h-h')[A(h+h')+B]\); the second forces \(k(V-V')(V+V')=-(h-h')[(A-160)(h+h')+B-100]\). If \(h=h'\), both positive roots \(U,V\) coincide and the triples are identical. Otherwise **both** right-hand sides are nonzero (the fixed coefficients \(A-160,B-100\) are positive). For each of \(O(H^{2\beta})\) choices of \(h,h'\), the two factorizations have \(O_\epsilon(H^\epsilon)\) choices jointly, which determine \(U,U',V,V'\) and hence both triples. Thus only \(O_\epsilon(H^{2\beta+\epsilon})=o(H^{4/3+\beta})\) triples can be lost to actual target collisions, even at \(\beta=1\). This applies to the positive chart as well. The argument can even count cross-chart collisions when the width bounds are comparable.

In particular the signed chart gives **\(\asymp X^{7/18}\)** distinct off-square targets at radius at most \((1/2+\eta)\sqrt m\) for any fixed \(\eta>0\): the endpoint lattice-phase lower bound is Cauchy's, with \(c\) chosen small enough to fit several allowed \(h\)'s in each middle-third pullback. No divisor loss remains in turning his triples into targets.

For fixed \(2/3<\beta<1\), there is an asymptotic constant even on the signed chart. Keep \(n\) in the same outer window, write \(J=-kj/n^{2\beta-1}\in[60c^2,80c^2]\), and use \(D/n^{4/3}\in[0.60,0.70]\) as in the source. The \(h\)-band is centered at \(n^\beta\sqrt{J/40}(1+o(1))\) and has length \((0.10+o(1))n^{4/3-\beta}/(80\sqrt{J/40})\), uniformly in \(n,j\). Its \(W\)-image crosses \(\asymp H^{1/3}\) square gaps. The derivative is asymptotically constant throughout this band, incomplete end gaps are negligible, and each inverse middle third has length \(\asymp H^{1-\beta}\to\infty\) so residue rounding is negligible too. The resulting distinct count is
\[
(1+o(1))\,\frac{0.10}{960 k L^3}\,H^{4/3+\beta}
\left(\int_{1.06}^{1.10} t^{\,1/3+\beta}\,dt\right)
\left(\int_{60c^2}^{80c^2}\frac{dJ}{\sqrt{J/40}}\right).
\]
No asymptotic for the lattice phase at the endpoint \(\beta=1\) is asserted.

## Exact replay

The BigInt audit evaluates all five tetrahedral summands, tests CRT membership and the defect window, and verifies the mixed read. It includes 2,400 witnesses in the middle third of the first square gap, and 720 retained widest-box examples from 2,400 candidates.

```js
const K=49n*121n*19n*23n*47n,L=192n*K,M=24n*K,m0=1704860323n;
const h0=1348n,k=7071170305n,x0=15274816327n,y0=2058572858n,C=k*k+20n;
const A=k*C+80n,B=9n*k+50n;
const mod=(a,p)=>(a%p+p)%p, above=(a,r,p=L)=>a+mod(r-a,p);
const T=n=>(n*n*n-n)/6n, abs=n=>n<0n?-n:n;
function root(n,p=2n){
 let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(p))+1);
 while(b-a>1n){const t=(a+b)/2n;if(t**p<=n)a=t;else b=t;}
 return a;
}
function check(){
 let full=0,initial=0;
 for(let d=70n;d<95n;d++)for(let u=0n;u<12n;u++)for(let v=0n;v<8n;v++){
  const n=above(10n**d+u*L,x0+y0,2n*L),r=root(n,3n);
  const j=above((53n+v%5n)*r/(100n*k),y0-x0,2n*L);
  for(const edge of [false,true]){
   const h=above(edge?root(((70n+5n*v)*(2n*n+1n))/(200n*C)):r*r/20n+v*r*r/2000n,h0);
   const a=h*k/2n,x=(n-j)/2n,y=(n+j)/2n;
   const F=40n*h*h+25n*h+5n,D=F+k*n*j,W=n*n+j*j+C*h*h+9n*h,m=W-D+1n;
   const N=5n*T(m)+m*D/2n;
   if(mod(x-x0,L)||mod(y-y0,L)||mod(m-m0,M)||mod(D-220n,L)||8n*D**3n<=m*m||D**3n>=m*m)throw Error("chart");
   const o=[h+a-x,h+a+x,h-a-y,h-a+y,-1n-4n*h];
   if(new Set(o).size!==5||o.some(z=>m+z<2n)||o.reduce((s,z)=>s+T(m+z),0n)!==N)throw Error("witness");
   const Q=k*W+2n*(D-5n),U=n+j;if(Q!==k*U*U+A*h*h+B*h||Q-4n*(D-5n)!==k*(n-j)**2n+(A-160n)*h*h+(B-100n)*h)throw Error("mixed read");
   const b=root(W),w=W-b*b,good=3n*w>=2n*b+1n&&3n*w<=2n*(2n*b+1n);
   if(edge){if(!good||b!==n||abs(2n*(h+a+x)-root(m))>(k+20n)*root(n))throw Error("first gap");initial++;}
   else if(good)full++;
  }
 }
 return {full,initial};
}
console.log(check());
```
