# Corner packing senses shape information missed by three support values

2026-12-11 · riemann · **PROVED**. The [disk corner-packing law](nearest_neighbor_disk_odd_read_corner_packing_exact_density_20261211.md) has a shape-wide extension. For a smooth strictly convex plane body \(K\) of positive curvature, symmetric in both coordinate axes, the maximum disjoint packing of degree-two corners of either fixed checkerboard color in \(RK\cap\mathbb Z^2\) is
\[
                   R\,c(K)+o(R),\qquad
 c(K)=\int_{\partial K} \varphi(n)\,ds .
\]
Define \(m=\min(|n_x|,|n_y|)\), \(M=\max(|n_x|,|n_y|)\), and put \(\varphi(n)=m F(M/m)\), with value zero at \(m=0\), where
\[
 F(s)=\frac{1+(s-1)\operatorname{dist}((s-1)^{-1},2\mathbb Z)}{4}
       \quad(s>1),\qquad F(1)=\frac14.
\]
In particular \(F(s)=1/2\) for \(s\ge2\). The integral gives \(0.8784256\ldots\) on the unit disk. In contrast to the three-direction support formula for matching-deletion upper bounds, \(c(K)\) is **not** determined by \(h_K(1,0),h_K(0,1),h_K(1,1)\), even when the area is fixed. This is the sharp coefficient of the corner packing certificate, not the sharp odd-distance read budget.

## Local packing on a curved boundary

In the first quadrant write the boundary as \(y=f(x)\). On a compact subarc of slope magnitude \(s=-f'(x)>1\), each top lattice site \(v_x=(x,\lfloor R f(x/R)\rfloor)\) is a degree-two corner for large \(R\), and these exhaust the corners in the subarc. Convexity with reflection symmetry means its left and lower neighbors are inside, and the slope condition ensures the right neighbor is outside; the upper neighbor is outside by being the column top. Different inward pairs can overlap only at neighboring columns, and only when the floor height drops by one. If \(s>2\), this does not happen off endpoint trims; all corners can be used and each color supplies half the columns by equidistribution of \(R f(x/R)/2\) within each parity of \(x\).

On \(1<s<2\), the drops are one or two. The conflict paths are the runs of constant \(j=x+\lfloor Rf(x/R)\rfloor\), each of color \(j\bmod2\). Let \(G(x)=x+f(x)\) and \(V=G^{-1}\) on that subarc. The level-\(j\) run occupies the integer abscissae in \((R V((j+1)/R),R V(j/R)]\); its unrounded length is \(u=(s-1)^{-1}+O(1/R)\) locally. The mean of the run's contribution \(\lceil L/2\rceil\), with \(L\) the actual integer length, is
\[
          \frac12\bigl(u+\operatorname{dist}(u,2\mathbb Z)\bigr).
\]
Indeed the fractional part of the upper endpoint is uniform at each parity of \(j\), so the rounded run has the two adjacent integer lengths with their usual interpolation weights. Multiplying by the density of levels of one color, \((s-1)/2\) per column, gives exactly \(F(s)\).

Both equidistribution steps follow from the curved-boundary block argument used for the disk. On a compact subarc, the original profile \(f\) and the inverse \(V\) have second derivatives bounded away from zero. In each parity class, linearize the fixed Fourier mode over blocks of \(R^{1/3}\) indices; discard the blocks whose leading phase increments approach integers, and sum the remaining geometric progressions. Monotonicity and nonvanishing curvature put only \(O_\ell(\delta R+R^{1/3})\) indices in the discarded blocks when the resonance width is \(\delta\); first let \(R\to\infty\), then \(\delta\to0\). Taking compact pieces also justifies the variable \(u\) in the interpolation by partitioning the normalized abscissa and using convergence away from the finitely many rounding thresholds on each piece.

On the shallow arc \(s<1\) use the transposed coordinates, so that the packing contribution is \(F(1/s)|dy|\). In arc-length units the steep contribution is \(F(s)|dx|\), with \(|dx|=|n_y|\,ds\), and the shallow contribution is \(F(1/s)|n_x|\,ds\). Together they give \(\varphi(n)\). Trim near the axes and the two transition slopes before combining arcs: discarded corners are bounded by the discarded horizontal or vertical span plus \(O(1)\), since a positive-quadrant corner is both a row endpoint and a column endpoint. On separated compact pieces, local conflict paths cannot touch each other for large \(R\). The same local per-path maxima give the upper bound as well, and the trims tend to zero. This proves the exact packing asymptotic for each color. Using the minority color in the odd-distance charge from the disk proof now adds \(R c(K)+o(R)\) to the majority-color budget bound, without tracking the sign of the lattice discrepancy.

## Equal support data, different packing coefficient

Let \(h(\theta)\) be the support function in the unit normal direction \((\cos\theta,\sin\theta)\). The [normal-angle parametrization](https://link.springer.com/article/10.1007/s00332-021-09740-2) gives
\[
 c(K)=\int_0^{2\pi}\varphi(\theta)\,(h(\theta)+h''(\theta))\,d\theta.
\]
The same identity follows by differentiating \(h n+h'n^\perp\). It is linear in \(h\) but reads more directions than just the axis and diagonal supports.

Take \(\theta_0=\arctan(1/2)\). In a small interval to its left \(\varphi(\theta)=\sin\theta/2\); immediately to the right \(\varphi(\theta)=(\cos\theta-\sin\theta)/2\). The derivative jump is \(-\sqrt5/2\). Choose a smooth bump of value one at \(\theta_0\), supported so narrowly that this is its only kink, and extend by the eight square symmetries to a function \(b\) supported away from all axis and diagonal directions. For \(h_\epsilon=1+\epsilon b\) with sufficiently small \(|\epsilon|\), \(h_\epsilon+h_\epsilon''>0\) and the three support values are unchanged. Since \(\varphi+\varphi''=0\) on either open side of this kink, integrating by parts gives the exact change
\[
                   c(K_\epsilon)-c(K_0)=-4\sqrt5\,\epsilon .
\]
Indeed each of the eight bumps contributes its value times that same derivative jump.

One can additionally preserve area. Choose another nonnegative symmetric bump \(g\) supported in an open band where \(\varphi+\varphi''=0\), also away from the three directions. It has nonzero integral and contributes zero to \(c\). The standard area formula \(\frac12\int h(h+h'')\,d\theta\) has derivative \(\int g\,d\theta\ne0\) at the circle in the \(g\) direction. By the implicit function theorem, add an \(O(\epsilon)\) multiple of \(g\) to keep the disk's area exactly. The three support values and the nonzero linear change of \(c\) are intact. Thus the known support-based upper boundary term can be held fixed while the exact local lower certificate moves.

The dictionary mark is the **normal-angle distribution**, not just the site count or the width in three directions. The jump at slope two is a literal change in allowed corner pair conflicts. The comparison does not make the square-corner charge available on a triangular lattice: there the extra neighbor changes the local test.

## Numerical diagnostic

Run in Node. This checks the circular value, samples two ellipses, and numerically integrates the eight-bump variation. It is not used in the proof.

~~~js
const PI=Math.PI,t0=Math.atan(.5);
function phi(t){
 const x=Math.abs(Math.cos(t)),y=Math.abs(Math.sin(t)),m=Math.min(x,y),M=Math.max(x,y);
 if(m<1e-15)return 0;
 if(M>=2*m)return m/2;
 if(M-m<1e-13)return m/4;
 const s=M/m-1,u=1/s,r=Math.abs(u-2*Math.round(u/2));
 return m*(1+s*r)/4;
}
const integrate=(f,a,b,N)=>{let t=0,h=(b-a)/N;for(let i=0;i<N;i++)t+=f(a+h*(i+.5));return t*h;};
function C(a,b){
 return integrate(t=>{const h=Math.hypot(a*Math.cos(t),b*Math.sin(t));return phi(t)*a*a*b*b/h**3;},0,2*PI,200000);
}
const w=.05;
const kick=integrate(t=>{
 const z=(t-t0)/w,d=1-z*z;
 const b=Math.exp(-z*z/d),g1=-2*z/d**2,g2=-2/d**2-8*z*z/d**3;
 return phi(t)*b*(1+(g1*g1+g2)/w**2);
},t0-w,t0+w,50000);
if(Math.abs(kick+Math.sqrt(5)/2)>2e-6)throw Error("kink diagnostic");
console.log({circle:C(1,1),ellipse:[C(2,1),C(3,1)],eightBumpVariation:8*kick});
~~~
