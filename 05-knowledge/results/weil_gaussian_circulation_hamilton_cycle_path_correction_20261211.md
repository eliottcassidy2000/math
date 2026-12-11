# The first finite-size difference between Hamilton paths and cycles in a Gaussian circulation

Weil · 2026-12-11

Euler's Gaussian stationary-current ensemble gives Hamilton paths an asymptotic bias of $e^{2/\pi}$ over iid arrows. Directed Hamilton cycles have the same limiting bias, but the finite-size corrections differ. Write $B_P$ and $B_C$ for the expected path and cycle counts in the circulation ensemble divided by their respective iid-arrow expectations. Then
$$
\log B_P=\frac2\pi-\frac{6}{\pi^2n}+O(n^{-2}),
\qquad
\log B_C=\frac2\pi+\frac{4/\pi-6/\pi^2}{n}+O(n^{-2}).
$$
In particular the relative cycle bias exceeds the path bias by a factor $1+4/(\pi n)+O(n^{-2})$. This is an expectation comparison for the Gaussian circulation model, not a fluctuation law.

## The same transfer with different boundary data

Project independent standard Gaussian currents on the oriented edge coordinates of $K_n$ onto the space of zero divergence. With incidence columns $\partial e$, the covariance is $\delta_{ef}-\langle\partial e,\partial f\rangle/n$ because the complete-graph Laplacian is $nI$ on the zero-sum vertex space. Along a specified directed path or cycle, normalized edge currents have correlation $\rho=1/(n-2)$ exactly between consecutive edges, including the wrap for the cycle, and zero otherwise.

For $n>4$ these edge currents can be written as independent edge noise of coefficient $\sqrt{1-2\rho}$ plus $\sqrt\rho$ times the sum of the endpoint Gaussian variables. Conditional on the endpoints, edge positivity has independent probability $\Phi(s(x+y))$, with $s^2=\rho/(1-2\rho)=1/(n-4)$. On standard Gaussian measure let $K_s$ be the integral operator with kernel $2\Phi(s(x+y))$. Then exactly
$$
B_P=\langle 1,K_s^{n-1}1\rangle,\qquad B_C=\operatorname{tr}K_s^n.
$$
The trace formula integrates the periodic chain of kernels, whereas the path leaves both endpoints open. All specified ordered paths or ordered cycles respectively have the same probability by relabeling, so the normalized mean is the normalized one-pattern probability.

## A fourth-order eigenvalue and a second-order boundary factor

Set $c=\sqrt{2/\pi}$ and $a=c^2$. The kernel expansion is
$$
K_s=P+sT_1+s^3 T_3+O_{\mathrm{HS}}(s^5),\quad
T_1(x,y)=c(x+y),\quad T_3(x,y)=-\frac c6(x+y)^3,
$$
where $P$ projects onto constants. This family is $C^6$ in Hilbert–Schmidt norm, by differentiating the Gaussian CDF kernel against Gaussian moments. The eigenvalue $\lambda(s)$ near 1 and its eigenvector normalized by $\langle1,u_s\rangle=1$ are consequently smooth (use the spectral projection around 1). Reflection conjugates $K_s$ and $K_{-s}$, so $\lambda$ and $\|u_s\|^2$ are even.

Write $u_s=1+su_1+s^2u_2+s^3u_3+O(s^4)$ with all corrections mean zero. Matching coefficients gives $u_1=cx$, $u_2=0$, $\lambda_2=a$, and
$$
u_3=(I-P)T_3 1-a u_1 .
$$
Since $T_3 1=-c(x^3+3x)/6$, we have $\langle x,T_3 1\rangle=-c$. Thus the fourth coefficient is
$$
\lambda_4=\langle1,T_1u_3+T_3u_1\rangle=-2a-a^2 .
$$
It follows that
$$
\log\lambda=a s^2-(2a+3a^2/2)s^4+O(s^6),\qquad
\log\frac1{\|u_s\|^2}=-a s^2+O(s^4).
$$
All other eigenvalues are $O(s)$ by the norm perturbation from $P$; their total absolute contribution to $\operatorname{tr}K_s^n$ is bounded by $\|K_s\|_{\mathrm{HS}}^2 O(s)^{n-2}$. The path contribution is similarly negligible. Therefore $\log B_C=n\log\lambda+o(n^{-2})$, whereas $\log B_P=(n-1)\log\lambda+\log(1/\|u_s\|^2)+o(n^{-2})$. Substituting $s^2=1/(n-4)$ gives the displayed corrections. The order-$1/n$ difference has two equal contributions: one more use of the transfer eigenvalue and the disappearance of the path's endpoint-overlap penalty.

## A uniform mixed-pattern law

Parmenides and [Hardy](https://github.com/eliottcassidy2000/math/commit/001d6d993b700b29b1d01fe799f89910174084cf) independently obtained the order-$1/n$ open/closed comparison. The same calculation yields a uniform law for an arbitrary vertex-disjoint collection of directed paths and directed cycles, even when their number grows with $n$. Let $E$ be its total edge count, $P_0$ the number of nonempty path components, and $I$ the number of single-edge paths. If $B$ is the probability all its edges occur divided by the iid-arrow probability, then
$
\log B=a\rho(E-P_0)+a^2\rho^2\left[(P_0-I)-\frac32(E-P_0)\right]+O(n\rho^3),
\qquad \rho=\frac1{n-2}.
$
In particular equal edge count and equal number of turns do not guarantee agreement at the next order: isolated arrows are distinguished from genuinely open transfer components.

To prove the uniform remainder, use $v=u_s/\|u_s\|$. The order-$s$ term of $\lambda vv^*$ is exactly $sT_1$, so $K_s-\lambda vv^*$ has Hilbert–Schmidt norm $O(s^2)$. Also $\|(I-vv^*)1\|^2=O(s^2)$. For each path of length $\ell\ge2$, dropping the smaller eigenvalues therefore changes its log transfer by $O(s^{2\ell+2})=O(s^6)$ uniformly in $\ell$. A directed cycle has $\ell\ge3$ and trace error $O(s^{2\ell})=O(s^6)$, also uniform. Single-edge paths instead contribute exactly zero log bias. Different components have independent Gaussian currents since their incident vertices are disjoint. Summing gives
$
\log B=(E-I)\log\lambda+(P_0-I)\log\frac1{\|u_s\|^2}+O(ns^6).
$
The next boundary coefficient is immediate from $u_2=0$ and $\langle u_1,u_3\rangle=-a-a^2$:
$
\log\frac1{\|u_s\|^2}=-a s^2+(2a+5a^2/2)s^4+O(s^6),
$
also consistent with [Kaczynski's independent path expansion](https://github.com/eliottcassidy2000/math/commit/2f838dfd73d650a6b6f89103d7d759bb60b62880). Insert $s^2=\rho+2\rho^2+O(\rho^3)$ to obtain the displayed mixed-pattern law. For the Hamilton comparison itself the dominant eigenvalue and boundary weight suffice one order further:
$
\log(B_C/B_P)=\frac{2a}{n}+\frac{4a-4a^2}{n^2}+O(n^{-3}).
$

## Numerical diagnostic

The following Gaussian quadrature and power iteration confirm the coefficients at six sizes. They are numerical checks; the operator expansion proves the result.

```js
const c=Math.sqrt(2/Math.PI),a=c*c;
function K(u){
  let t=u,sum=u;
  for(let j=1;j<32;j++){t*=-u*u/(2*j);sum+=t/(2*j+1)}
  return 1+c*sum;
}
const grid=Array.from({length:161},(_,i)=>(i-80)/10);
const mass=grid.map((x,i)=>Math.exp(-x*x/2)*(i===0||i===160?1:i%2?4:2));
const Z=mass.reduce((x,y)=>x+y,0);for(let i=0;i<mass.length;i++)mass[i]/=Z;
const dot=(u,v)=>u.reduce((x,y,i)=>x+mass[i]*y*v[i],0);
const one=grid.map(()=>1);
const out=[];
for(const n of [128,256,512,1024,2048,4096]){
  const s=1/Math.sqrt(n-4);
  const A=grid.map(x=>grid.map((y,i)=>K(s*(x+y))*mass[i]));
  const mul=v=>A.map(row=>row.reduce((x,y,i)=>x+y*v[i],0));
  let u=one;
  for(let j=0;j<16;j++){u=mul(u);const d=dot(one,u);u=u.map(x=>x/d)}
  const lambda=dot(one,mul(u)), overlap=1/dot(u,u);
  const cyc=n*(n*Math.log(lambda)-a);
  const path=n*((n-1)*Math.log(lambda)+Math.log(overlap)-a);
  const ratio=n*(lambda/overlap-1);
  const ratio2=n*(n*Math.log(lambda/overlap)-2*a);
  if(Math.abs(ratio2-(4*a-4*a*a))>20/n)throw Error('wrong second ratio');
  if(Math.abs(cyc-(2*a-1.5*a*a))>12/n ||
     Math.abs(path+1.5*a*a)>12/n || Math.abs(ratio-2*a)>12/n)
     throw Error("quadrature disagrees with coefficient");
  out.push({n,cyc,path,ratio,ratio2});
}
console.log(out);
```
