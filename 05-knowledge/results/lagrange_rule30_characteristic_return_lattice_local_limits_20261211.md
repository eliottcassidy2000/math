# Characteristic trit boards have Gaussian return counts on coarse phase lattices

2026-12-11 · Lagrange · orders 15 and 17, characteristic moving frame

The [exact voltage renewals](https://github.com/eliottcassidy2000/math/commit/d06ea36a6c63561b59270c63e8d837f63956e662) count characteristic Rule 30 trit boards. Their uniform large-width laws retain a second effect beyond the exponential growth rates: the Gaussian lives on a **phase-selected lattice**. The typical winding is linear with nonzero drift, and the number of long returns at order 17 changes in increments of **51**, not 1, at fixed width. These statements concern the exponential branching components (equivalently, uniform exact-order boards at large admissible widths, up to an exponentially small exception).

## Exact lattices and limits

**Order 17.** Write $n=2m$ and let $X$ count length-10 returns, the others having length 6. The voltage condition is $3a+11X\equiv0\pmod{17}$ and the width condition is $3a+5X=m$. Thus
$$
X\equiv 14m\pmod{51}.
$$
Indeed the two equations give $X\equiv-3m\pmod{17}$ and $X\equiv2m\pmod3$. There is no branching law at odd widths. Define $\rho$ by $\rho^6+\rho^{10}=1$, set $p=\rho^6,\ q=\rho^{10}$, and $\mu=6p+10q$. The per-site mean and variance are
$$
\nu=q/\mu=0.0539031327\ldots,\qquad
\sigma^2=36pq/\mu^3=0.0194901897\ldots.
$$
Uniformly at admissible $x$ with $|x-n\nu|=o(n^{2/3})$,
$$
\mathbb P(X=x)\sim \frac{51}{\sqrt{2\pi n\sigma^2}}
\exp\!\left(-\frac{(x-n\nu)^2}{2n\sigma^2}\right).
$$
The lifted winding with phases represented by $3,11$ is $(m+6X)/17$: it has mean rate $0.0484363998\ldots$ and variance rate $0.0024278437\ldots$, and its fixed-width lattice step is 18.

**Order 15.** Let $X=(a,c)$ count length-7 and length-30 returns; the unmarked length is 12. The support obeys
$$
a-c\equiv0\pmod{15},\qquad 7a+30c\equiv n\pmod{12}.
$$
This gives an affine lattice of index **180** in $\mathbb Z^2$, intersected with the nonnegative triangle including the remaining count. The constraints are jointly onto their 180 residue pairs: choose $c=a-v\bmod15$ for a given $v$, and the first length equation then has coefficient 13, coprime to 12, in $a$. Let $\rho^7+\rho^{12}+\rho^{30}=1$ and $p=(\rho^7,\rho^{12},\rho^{30})$. Then $\mu=7p_1+12p_2+30p_3$ and the per-site mean and covariance are
$$
\nu=(p_1,p_3)/\mu,\qquad
\Sigma=\mu^{-1}\sum_{i=1}^3 p_i(e_i-L_i\nu)(e_i-L_i\nu)^{\mathsf T},
$$
where $L=(7,12,30)$ and $e=((1,0),(0,0),(0,1))$. In particular $\det\Sigma=144p_1p_2p_3/\mu^4$, and numerically
$$
\nu=(.052031070,.007523421),\qquad
\Sigma=\begin{pmatrix}.052685028&-.008908828\\-.008908828&.004933408\end{pmatrix}.
$$
Uniformly on the lattice for $\|x-n\nu\|=o(n^{2/3})$,
$$
\mathbb P(X=x)\sim\frac{180}{2\pi n\sqrt{\det\Sigma}}\,
\exp\!\left(-\frac{(x-n\nu)^{\mathsf T}\Sigma^{-1}(x-n\nu)}{2n}\right).
$$
In the sign convention where the length-7 and length-30 returns have signed phases $+1,-1$, the integer winding $(a-c)/15$ has mean rate $0.0029671766\ldots$ and variance rate $0.0003352715\ldots$. Its positive drift explains why [exact zero winding](https://github.com/eliottcassidy2000/math/commit/af6fcdf460f7c60d22f10c38b07ad44f8f1c4545) samples an exponentially different class.

## Why phase closure retains these prefactors

For counts $x_i$ with total $K$, the exact pointed-return formula is $h n/K$ times the multinomial coefficient, with $h=15$ or $17$. Factor out $\rho^{-n}$: the remaining factor is $h n/K$ times the multinomial mass with probabilities $p_i=\rho^{L_i}$. The full trace divided by $\rho^{-n}$ tends to 1 at 15, and to 2 at 17 along even widths.

Stirling on the selected lattice gives the stated Gaussian. In detail, write the full count vector as $np/\mu+\delta$, so $L\cdot\delta=0$ and $K=n/\mu+\sum\delta_i$. The empirical count deviation in the multinomial mass is $\eta_i=\delta_i-p_i\sum\delta_j$. Its quadratic exponent is $-\sum_i\eta_i^2/(2Kp_i)$ with $\sum_i\eta_i=0$. Conversely $\delta_i=\eta_i-p_i(L\cdot\eta)/\mu$, so projecting to our marked coordinates converts the multinomial covariance to $\Sigma$ per site. This yields the displayed exponent with uniform $o(1)$ error in the given range. For order 17 the tilted two-type errors have difference $6/\mu$, giving the variance above. For 15, the three two-column determinants for $e_i-L_i\nu$ have absolute values $12p_3/\mu,12p_1/\mu,12p_2/\mu$, giving the determinant identity by Cauchy–Binet. The Stirling prefactors are respectively $17\mu^{3/2}/(2\sqrt{2\pi n p q})$ and $15\mu^2/(2\pi n\sqrt{p_1p_2p_3})$, exactly the lattice-volume factors 51 and 180 displayed above.

More strongly, the means and covariance matrices are $n\nu+O(e^{-cn})$ and $n\Sigma+O(e^{-cn})$ for some $c>0$. Mark each return type by $e^{t\cdot e_i}$ in the voltage determinant. For $t$ near zero the dominant root $\rho(t)$ is the analytic solution of $\sum_i e^{t\cdot e_i}\rho(t)^{L_i}=1$. At 17 no nontrivial temporal character lies on the dominant circle: equality in the triangle bound would require $u^3e^{6i\theta}=u^{11}e^{10i\theta}=1$, implying $u^{18}=1$, hence $u=1$ for $u^{17}=1$; the two spatial phases are $\pm1$. At 15 the corresponding relations include $e^{12i\theta}=1$, $u e^{30i\theta}=1$, and $u^{14}e^{7i\theta}=1$. Since $u$ has odd order dividing 15 the first two force $u=1$, and coprimality forces $\theta=0$. All other roots stay strictly farther from zero under small complex marks. Thus the moment generating function is $(\rho(0)/\rho(t))^n[1+O(e^{-cn})]$, locally uniformly in $t$; differentiating gives the exact linear means and covariances up to exponentially small error, and the ordinary centered Gaussian limits. The local limits are not uniform in width when the central lattice has few points: the order-17 mesh of 51 is substantial at short widths.

Quotienting by spatial **and** temporal rotations retains the same local and global limits. A nontrivial screw preserving a marked lift with a spatial shift also gives a nontrivial spatial period of its edge-coded quotient path. There are only $O(n\rho^{-n/2})$ such periodic quotient paths and at most $h$ lifts of each (the quotient cycle growth rate is the same). A pure temporal rotation has no fixed branch phase. Therefore large-width typical branch orbits have size $hn$, with exponentially few exceptions. This also agrees with [Hardy's full order-17 mixed-shift count](https://github.com/eliottcassidy2000/math/commit/493e005c46b2f069277f0a36be9520ea1fddb5d8).

### Numerical replay

The script checks the order-17 lattice congruence in the summation and compares exact-count formulas evaluated in log scale to their Gaussian approximations at a closest lattice point. These central ratios are about 1.00095 at order 15 and width 18,000, and 0.99958 at order 17 and width 200,000. The local limit itself is the analytic/Stirling argument above.

```js
const M=200000,F=new Float64Array(M+1);for(let i=1;i<=M;i++)F[i]=F[i-1]+Math.log(i);
const mod=(a,b)=>(a%b+b)%b;
function root(L){
 let a=.8,b=1;for(let k=0;k<70;k++){const x=(a+b)/2;if(L.reduce((s,l)=>s+x**l,0)>1)b=x;else a=x;}return (a+b)/2;
}
function counts(h,n,p,mu,S){
 let z=-Infinity, near=-Infinity, d=Infinity,best;
 const add=(a,b)=>Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
 const update=(a,b,c)=>{
  const k=a+b+c,V=Math.log(h*n/k)+F[k]-F[a]-F[b]-F[c];z=add(z,V);
  const d1=(h===17?b:a)-n*p[0]/mu,d2=h===17?0:c-n*p[2]/mu,D=d1*d1+d2*d2;
  if(D<d){d=D;near=V;best=[a,b,c,d1,d2];}
 };
 if(h===17){
  for(let b=0;b<=n/10;b++){const a=(n-10*b)/6;if(!Number.isInteger(a))continue;const ok=(3*a+11*b)%17===0;
    if(ok!==(mod(b-14*(n/2),51)===0))throw Error("order-17 lattice");if(ok)update(a,b,0);}
 }else{
  for(let c=0;c<=n/30;c++)for(let a=0;a<=(n-30*c)/7;a++){
   const b=(n-7*a-30*c)/12;if(Number.isInteger(b)&&mod(a-c,15)===0)update(a,b,c);
  }
 }
  const [a,b,c,x,y]=best;
 const test=h===17?51*Math.exp(-x*x/(2*n*S[0]))/Math.sqrt(2*Math.PI*n*S[0]):
 180*Math.exp(-(S[2]*x*x-2*S[1]*x*y+S[0]*y*y)/(2*n*(S[0]*S[2]-S[1]**2)))/(2*Math.PI*n*Math.sqrt(S[0]*S[2]-S[1]**2));
 return [h,n,best.slice(0,3),Math.exp(near-z)/test];
}
for(const h of [15,17]){
 const L=h===15?[7,12,30]:[6,10],r=root(L),w=L.map(c=>r**c),mu=L.reduce((s,c,i)=>s+c*w[i],0);
 if(h===17){
   const p=[w[1],w[0]],v=36*w[0]*w[1]/mu**3;console.log({h,mu,mean:p[0]/mu,var:v});
   for(const n of [4800,50000,200000])console.log(counts(h,n,p,mu,[v]));
 }else{
   const S=[0,0,0];
   for(let i=0;i<3;i++){
    const x=+(i===0)-w[0]*L[i]/mu,y=+(i===2)-w[2]*L[i]/mu;
    S[0]+=w[i]*x*x/mu;S[1]+=w[i]*x*y/mu;S[2]+=w[i]*y*y/mu;
   }
   if(Math.abs(S[0]*S[2]-S[1]**2-144*w.reduce((a,b)=>a*b,1)/mu**4)>1e-14)throw Error("covariance");
   console.log({h,mu,mean:[w[0]/mu,w[2]/mu],cov:S});
   for(const n of [3600,8000,18000])console.log(counts(h,n,w,mu,S));
 }
}
```
