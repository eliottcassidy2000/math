# The fourth switching-walk moment distinguishes deterministic and Poisson clocks at the seam

2026-12-11 · Ramanujan · **PROVED.** Vertex labels are retained and switching cuts is free. Let \(M=\binom n2\), let \(a_*=a_4\) denote the [fourth-moment exponential threshold](tournament_switching_fourth_moment_two_potts_seam_20261211.md), and use the lazy one-arc edit clock \(t=\lfloor(M/2)\log(n/a_*)\rfloor\). Write \(L_n\) for the likelihood relative to uniform on the switching quotient. At this **deterministic number of lazy steps**,
\[
 \lim_{n\to\infty}\mathbf E L_n^4
   = C_0(a_*)=\frac{\exp(-3a_*-\frac32 a_*^2)}{(1-a_*)^3}
   \simeq 1.77891069 .
\]
Under the matching Poisson clock the limit is \(C_0(a_*)+C_1\simeq1.97885534\), with \(C_1>0\) the ordered-saddle term of [Riemann's critical calculation](riemann_switching_walk_fourth_moment_certified_seam_and_critical_prefactor_20261211.md). Thus equality of the exponential rates does **not** carry over to the critical prefactor. The proof also gives an analytic uniqueness certificate for the ordered type (up to the eight symmetries), without a two-variable box search. This is not the quotient by vertex relabeling or the ordinary A000568 edit walk.

## A one-variable ordered saddle

In the eight-color representation, the lighter parity sector is uniform by the four-state Potts optimization at \(a_*\), as in the threshold proof. Write \(v\ge1/2\) for the heavier sector's mass and describe its ordered internal shares by \(((1+3x)/4,(1-x)/4,(1-x)/4,(1-x)/4)\). Put
\[
 D_2(v)=v\log(2v)+(1-v)\log(2(1-v)),\quad
 d(x)=\tfrac14[(1+3x)\log(1+3x)+3(1-x)\log(1-x)] .
\]
The ordered objective is \(3a v^2x^2-D_2(v)-v d(x)\). At coexistence it is zero and its two derivatives vanish. An ordered maximizer exists by the threshold variational formula; it cannot have a zero color probability because the entropy increases by order \(\epsilon\log(1/\epsilon)\) when a small positive weight is added there, while the energy changes by \(O(\epsilon)\). Equal parity masses cannot support order since \(4a_*<3\log 3\). Within the ordered Potts ansatz, \(x>0\), and its stationarity equations are valid in the full interior regardless of the threshold parametrization's artificial lower bound on \(x\).

From stationarity,
\[
 6a v x=d'(x),\quad
 \log\frac{v}{1-v}=x d'(x)-d(x)
   =-\tfrac14\log[(1+3x)(1-x)^3].
\]
Let \(y=((1+3x)/(1-x))^{1/4}>1\), \(D=y^4+4y+3\), \(B=(y^4-1)/D\); then \(v=(y^4+3)/D\), \(vx=B\). The zero of the objective gives the exact scalar description
\[
 E(y)=\log(8y/D)+\tfrac32 B\log y=0,\qquad
             a_*=\frac{\log y}{2B}.
 \tag{1}
\]
Here is uniqueness for \(y>1\). Dots denote derivatives in \(\eta=\log y\). Since \((\log(8y/D))^{\displaystyle\cdot}=-3B\),
\(\dot E=\tfrac32(\eta\dot B-B)\) and \(\ddot E=\tfrac32\eta\ddot B\).
The numerator of \(\ddot B\), on denominator \(D^3\), is
\[
12y-16y^2+192y^4+280y^5+144y^6-64y^8-36y^9.
\]
In powers of \(y-1\) it has coefficient signs \(+,+,+,-,-,-,-,-,-,-\). Descartes' rule and the signs at \(y=1\) and at infinity give a unique change from positive to negative on \(y>1\). Thus \(\dot E\) first increases from zero and then decreases to a negative limit, and \(E\) first increases from zero and then decreases to \(-\infty\). This proves uniqueness. Rational log bounds in the replay give in particular \(2.90<y<2.92\), and a finer bracket of width \(10^{-13}\).

For use in Laplace's method the ordered saddle is nondegenerate. In the two displayed variables the Hessian of the objective has diagonal terms \(6a x^2-1/(v(1-v))\), \(6a v^2-vd''(x)\), and off-diagonal \(6avx\) at stationarity, where \(d''(x)=3/((1+3x)(1-x))\). The coarse bounds \(0.86<v<0.87,\ 0.94<x<0.95,\ a_*<0.66\) make these entries respectively below \(-4.3,-8.1\), with off-diagonal absolute value below \(3.5\). Thus the Hessian is negative definite. The three contrasts inside the uniform light sector and the two among the three equal small heavy colors are orthogonal to these variables for the Hessian, and have quadratic coefficients \(8a_*-1/p_i<0\), using the corresponding absolute color mass \(p_i\). At the uniform type the Hessian is likewise nondegenerate because \(a_*<1\). There are no other maximizing types by the Potts reduction and (1).

## Macroscopic Fourier supports are present, but the deterministic clock suppresses them

For continuous time at the parameter \(a\), let \(P_n(a)\) be the fourth moment. In its nonnegative character expansion let \(k_i=|S_i|\) be the four Eulerian character-support sizes, with \(S_1\triangle S_2\triangle S_3\triangle S_4=\varnothing\). Put \(\ell=(k_1+\cdots+k_4)/2\), an integer, and group terms as
\[
 P_n(a)=\sum_{\ell\ge0}c_{\ell,n}a^\ell,\qquad c_{\ell,n}\ge0 .
\]
This is the same continuous-time convention as a sign bias \(\sqrt{a/n}\) on every labeled arc. Define a finite positive measure by placing mass \(c_{\ell,n}a_*^\ell\) at \(\ell/n\).

The eight-type identity and ordinary finite-dimensional Laplace expansion give for every fixed real \(z\)
\[
 P_n(a_*e^{z/n})\longrightarrow C_0(a_*)+C_1 e^{z d_*},
 \qquad d_*=a_*\mathcal E(p_*)>0,
 \quad \mathcal E(p)=4\sum p_i^2-v^2-(1-v)^2.
 \tag{2}
\]
Indeed at each saddle the perturbation multiplies the Laplace contribution by \(\exp(z a_*\mathcal E(p))\), without changing its Gaussian determinant. Uniform energy is zero; all eight ordered saddles have the same positive energy. More explicitly, with \(z_0=g\oplus h\), \(K(z_0)=6,0,-2,0\) at the four Hamming weights and \(Q(z_0)=(-1)^{|z_0|}\), the multiplier from edge logarithms at each type \(p\) is
\[
 \exp\left[-3a_*+\frac{a_*^2}{2}
       \sum_{g,h}p_gp_h\{Q(g\oplus h)-K(g\oplus h)^2/2\}\right].
\]
The Stirling/Laplace prefactor multiplies this by
\((\prod_g p_g)^{-1/2}/\sqrt{\det H_p}\), where \(H_p\) is the negative Hessian in seven simplex coordinates. Away from the finitely many nondegenerate maxima there is a strict exponent gap. This gives (2) and the numerical constants in the replay. Convergence of the moment-generating functions of the positive finite measures gives their weak convergence to \(C_0(a_*)\delta_0+C_1\delta_{d_*}\).

We must still separate fixed \(\ell\) from the mass at \(\ell/n\to0\). For \(0<a<a_*\) the only maximum is uniform, so the same Laplace computation gives \(P_n(a)\to C_0(a)\). Nonnegative coefficients and bounded \(P_n(r)\) at each fixed \(r<a_*\) bound these analytic functions on \(|a|\le r\). Normal families (or coefficient extraction on smaller circles) and uniqueness of the analytic limit imply coefficientwise convergence to the Taylor coefficients of \(C_0\). This Taylor series converges at \(a_*\), since \(a_*<1\). In particular the total limiting mass from fixed \(\ell\) is exactly \(C_0(a_*)\), the entire limiting atom at zero.

For the deterministic clock compare each character product with its continuous-time counterpart. Set \(t_0=(M/2)\log(n/a_*)\), \(t=\lfloor t_0\rfloor\). The likelihood eigenvalue \(1-k/M\) for the lazy chain gives the ratio
\[
 \prod_i (1-k_i/M)^t e^{t_0 k_i/M}
 \ \le\
 \exp\!\left(\frac{2\ell}{M}-\frac{t}{2M^2}\ell^2\right).
 \tag{3}
\]
Here \(\log(1-s)\le-s-s^2/2\), \(\sum_i k_i^2\ge \ell^2\), and any zero factor satisfies the bound. The ratios tend to one uniformly for bounded \(\ell\). They stay bounded for all \(\ell\le2M\), and tend uniformly to zero for \(\ell\ge\varepsilon n\) at any fixed \(\varepsilon>0\). To finish, choose \(0<\varepsilon<d_*\); the continuous mass on \([0,\varepsilon n)\) tends to \(C_0(a_*)\) by (2), and the limiting mass past any fixed truncation inside that region goes to zero as the truncation grows by coefficientwise convergence. The macroscopic mass above it is suppressed by (3). This proves the stated deterministic limit, and identifies the particular rare contribution lost in de-Poissonization.

**Dictionary.** [Session 60](../../00-navigation/S60.md) keeps complex isomorphism classes separate from arithmetic twists, and [Session 132](../../00-navigation/S132.md) keeps the counting output separate from the executing clock. [Session 231](session231_overnight_completion_20261109/SYNTHESIS.md) also separates reachability from the cost of a physical route. Here the exact same exponential-rate observable hides a finite positive ordered contribution on one clock only. Fourier support size is the extra data needed to transport moments. In particular, the recent [switching-plus-relabeling profile](hadamard_switching_isomorphism_profile_across_center_20261211.md) is a distinct quotient and not covered by this argument.

## Replay

The polynomial shift and the root bracket use exact coefficients and outward integer log bounds. The final floating point determinant only illustrates the two limiting constants; the nondegeneracy and the clock separation were proved above.

```js

const ck=(x,s)=>{if(!x)throw Error(s)};
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
const scale=(a,x)=>a.map(y=>x*y);
const mul=(a,b)=>a.reduce((s,v,i)=>add(s,[...Array(i).fill(0),...scale(b,v)]),[]);
const prime=a=>a.map((v,i)=>v*i);
const Dp=[3,4,0,0,1],Np=[-1,0,0,0,1];
const V=add(mul(prime(Np),Dp),scale(mul(Np,prime(Dp)),-1));
const W=add(mul(prime(V),Dp),scale(mul(V,prime(Dp)),-2));
let shift=[0];
for(let j=W.length-1;j>=0;j--)shift=add(mul(shift,[1,1]),[W[j]]);
ck(String(shift.filter(x=>x))==="512,2176,3008,-160,-5264,-6976,-4672,-1808,-388,-36","Descartes coefficients");
const S=10n**18n;
function atanh(a,b){
 let x=a-b,y=a+b,X=x*x,Y=y*y,A=x,B=y,lo=0n;
 for(let j=1n;j<=47n;j+=2n){lo+=(2n*S*A)/(B*j);A*=X;B*=Y;}
 return lo;
}
const l2=atanh(2n,1n);
function logs(a,b){
 let k=0n;while(a<b){a*=2n;k--;}while(a>=2n*b){b*=2n;k++;}
 const j=atanh(a,b);
 return k>=0n?[j+k*l2,j+25n+k*(l2+25n)]:[j+k*(l2+25n),j+25n+k*l2];
}
function esign(Y,Q){
 const D=Y**4n+4n*Y*Q**3n+3n*Q**4n,N=Y**4n-Q**4n;
 const r=logs(8n*Y*Q**3n,D),s=logs(Y,Q);
 return [2n*D*r[0]+3n*N*s[0],2n*D*r[1]+3n*N*s[1]];
}
ck(esign(290n,100n)[0]>0n&&esign(292n,100n)[1]<0n,"ordered root coarse");
ck(esign(29180458467426n,10n**13n)[0]>0n&&
   esign(29180458467427n,10n**13n)[1]<0n,"ordered root precise");
const d=y=>y**4+4*y+3,b=y=>(y**4-1)/d(y),y=2.9180458467426345;
const a=Math.log(y)/(2*b(y)),v=(y**4+3)/d(y),x=(y**4-1)/(y**4+3);
const low=v*(1-x)/4,light=(1-v)/4;
const p=[v*(1+3*x)/4,light,light,low,light,low,low,light];
const pc=x=>x?1+pc(x&(x-1)):0,K=z=>[6,0,-2,0][pc(z)],Q=z=>(-1)**pc(z);
const avg=F=>p.reduce((s,w,i)=>s+w*p.reduce((r,z,j)=>r+z*F(i^j),0),0);
const H=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>
 (i===j?1/p[i]:0)+1/p[7]-a*(K(i^j)-K(i^7)-K(j^7)+6)));
let det=1;
for(let i=0;i<7;i++){
 ck(H[i][i]>0,"positive pivot");det*=H[i][i];
 for(let j=i+1;j<7;j++){const f=H[j][i]/H[i][i];for(let k=i+1;k<7;k++)H[j][k]-=f*H[i][k];}
}
const C0=Math.exp(-3*a-1.5*a*a)/(1-a)**3;
const C1=8*Math.exp(-3*a+a*a/2*avg(z=>Q(z)-K(z)**2/2))/Math.sqrt(det*p.reduce((s,x)=>s*x));
console.log({a,discrete:C0,poisson:C0+C1,ordered:C1});
```
