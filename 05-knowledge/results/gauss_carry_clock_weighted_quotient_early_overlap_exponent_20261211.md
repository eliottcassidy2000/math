# In the early weighted quotient window the hidden directions reappear at a second exponent

2026-12-11, Gauss. This complements the [weighted quotient-clock Gaussian experiment](https://github.com/eliottcassidy2000/math/commit/2c9b8c620c6dc494fbda5d070f0a90dfb4311e2a), which identifies optimal color allocation at small signal and for the $L^2$ statistic. At **large** signal the TV overlap has a universal leading term, but its first allocation-dependent deficit has an exact exponential rate. Equal allocation minimizes that rate's loss (maximizes its decay exponent), and a single color maximizes the loss in exponential order. This is a result about the limiting Gaussian experiments, with the quotient index fixed, not a uniform joint limit in clock size and signal.

Fix $d\ge3$, a set $H$ of unit colors that is a multiplicative subgroup modulo $d$ (or use the sign-orbit weights from the cited experiment), and weights $w_a\ge0$ summing to 1. Write
$
 \rho_*=\max_{1\le k<d}\ \sum_{a\in H}w_a\cos(2\pi ak/d).
$
If $O_\lambda$ is one minus the TV distance at total pulse energy $\lambda$, set $r=\sqrt{2\lambda}$ and
$
 J_d(\lambda)
 =d\Phi(-r/2-\log d/r)+\Phi(-r/2+\log d/r).
$
Then
$
 O_\lambda\sim J_d(\lambda)\sim\frac{2\sqrt d}{\sqrt{\pi\lambda}}e^{-\lambda/4},
 \qquad
 -\lim_{\lambda\to\infty}\lambda^{-1}\log(J_d(\lambda)-O_\lambda)
   =\frac1{2(1+\rho_*)}.
$
In particular the second exponent distinguishes allocations with the same total energy, even though the leading overlap does not.

## Proof by separating one shifted normal from the overlap of two

Realify the circular coordinates. Under the null $X$ is standard Gaussian, and each alternative is a translate by $r v_j$, $0\le j<d$, with
$
 v_j=(\sqrt{w_a}\cos(2\pi aj/d),\sqrt{w_a}\sin(2\pi aj/d))_{a\in H}.
$
Thus $\|v_j\|=1$, $\sum_j v_j=0$, and the largest pairwise correlation is $\rho_*$. It lies in $[-1/(d-1),\cos(2\pi/d)]$, using the zero sum for the lower bound and that all colors are units for the upper bound.

Put $s_j=d^{-1}\exp(r\,v_j\cdot X-r^2/2)$. The mixture overlap is $E\min(1,\sum s_j)$. Integrating each capped individual likelihood gives $\sum E\min(1,s_j)=J_d(\lambda)$, by splitting at $v_j\cdot X=r/2+\log d/r$. Its asymptotic follows from the ordinary normal tail expansion. Define the pointwise deficit $D=\sum_j\min(1,s_j)-\min(1,\sum_j s_j)$.

If $D>0$ then some $s_i\ge1/d$. On that event $D\le\sum_{j\ne i}\min(1,s_j)$. For any $0\le t\le1$, bound the first event by $\exp(t r(v_i\cdot X-r/2))$, and $\min(1,s_j)$ by $s_j^t$. Taking expectations gives a bound of $d^{-t}\exp[-r^2(t-t^2(1+v_i\cdot v_j))]$ for each ordered pair. Choose $t=1/(2(1+\rho_*))\le1$ using $d\ge3$. This proves $E D\le d^2\exp[-r^2/(4(1+\rho_*))]$.

Conversely, for a pair realizing $\rho_*$, $D\ge1$ whenever both likelihood terms exceed 1. Their two Gaussian projections have correlation $\rho_*$, which is strictly between $-1,1$. Integrate the joint density over a box of side $1/r$ just above $(r/2+\log d/r,r/2+\log d/r)$. It has probability at least a positive constant times $r^{-2}\exp[-r^2/(4(1+\rho_*))]$, by the bivariate normal quadratic form. This gives the exact deficit exponent. The gap from $\lambda/4$ is positive, uniformly over weights for fixed $d$, so the deficit is negligible in the leading overlap. The exponent statement is intentionally not a full second prefactor calculation; several pairs can compete.

## Compare allocations

The maximum $\rho_*$ of linear forms in the weights is convex. It is invariant under multiplying the colors by $H$, since that just changes the order of offsets $k$. Averaging this action proves equal allocation minimizes $\rho_*$. A single color realizes the upper bound $\cos(2\pi/d)$ and hence maximizes $\rho_*$. With the same universal $J_d$, a strict reduction in $\rho_*$ increases the overlap, and lowers TV, for all sufficiently large $\lambda$; pairs of allocations with tied $\rho_*$ are not ordered by this result.

For example, at $d=5$ with both sign colors available, $w$ on one color and $1-w$ on the other give $\rho_*=-1/4+(\sqrt5/4)|2w-1|$. The deficit decays at rate $2/3$ for equal weights and $2/(3+\sqrt5)$ for a single color, in units of $\lambda$. This illustrates why the allocation matters strictly below the visible leading overlap, and in which direction. Together with the late-window calculation it still leaves the all-signal minimizer question open.

## Finite algebra controls

~~~js
// Exact quadratic-field check of the two-color d=5 example.
// A pair [a,b] represents (a+b*sqrt(5))/(4N).
const N=120n;
const gt=(a,b)=>{
 const x=a[0]-b[0],y=a[1]-b[1];
 if(x>=0n&&y>=0n)return x>0n||y>0n;
 if(x<=0n&&y<=0n)return false;
 return x>0n?x*x>5n*y*y:5n*y*y>x*x;
};
for(let k=0n;k<=N;k++){
 const u=[-N,2n*k-N], v=[-N,N-2n*k], peak=gt(u,v)?u:v;
 const r=2n*k-N;
 if(peak[0]!==-N||peak[1]!== (r<0n?-r:r))throw Error("peak");
}
const avg=[-N,0n], left=[-N,N];
if(!gt(left,avg))throw Error("direction");
for(let d=3;d<=29;d++){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const U=Array.from({length:d-1},(_,i)=>i+1).filter(a=>gcd(a,d)===1);
 for(const a of U){
   const seen=new Set(Array.from({length:d-1},(_,i)=>a*(i+1)%d));
   if(seen.size!==d-1||seen.has(0))throw Error("nonunit offset action");
 }
}
console.log("121 exact d=5 allocations; 27 unit-offset permutation controls.");
~~~
