# Erdős #25: an interior Charlier sieve uses less degree than the hit threshold

**Proved for structured rare prime banks.** At mean \(\lambda=j/2+o(1)\), degree \(\lceil14\lambda/25\rceil\) suffices for a phase-uniform polynomial upper count of bounded relative Haar mass. In particular this is about \(0.28j\), below the required occupancy \(j\) itself. More generally every fixed \(\lambda/j\to\alpha\in(0,1)\) admits degree \(j-\lambda+O(\log j)\), with an explicit better range from a one-variable spectral edge. This replaces the earlier degree \(j+2\lambda+o(\lambda)\) when **bounded** relative mass suffices. It neither gives asymptotic cost one at these lower degrees nor settles [Erdős #25](https://www.erdosproblems.com/25) outside the bank setting.

## 1. Move the square off the endpoint

Use the [previous Charlier comparison](erdos25_charlier_square_bank_startup_erdos_20261211.md). The bank \(B\) has distinct primes, fixed arbitrary phases, match probabilities \(b_p=1/p\), and occupancy \(N\). Let \(\lambda=\sum b_p=\alpha j+o(1)\), \(\max b_p\le j^{-3}\), and take the Poisson mean \(\Lambda=\sum b_p/(1-b_p)=\lambda+O(j^{-2})\). Let \(w(y)=e^{-\Lambda}\Lambda^y/y!\), let \(p_i\) be the orthonormal Charlier polynomials, and set
\[
 K_m(t,y)=\sum_{i=0}^m p_i(t)p_i(y),\qquad
 L_m(t)=w(t)K_m(t,t).
\]
For an exact occupancy \(k\), choose nonnegative integers \(l,t,m\) with \(l+t=k\) and \(l+2m\le d\). A nonnegative degree-\(d\) upper estimate for \(1_{N=k}\) is
\[
 S_k(N)=\frac{\binom Nl}{\binom kl}
             \left[\frac{K_m(t,N-l)}{K_m(t,t)}\right]^2 .
\]
At \(N=k\) it equals 1. Under exact Poisson law with mean \(\Lambda\) its mean is \(w(k)/L_m(t)\), from the falling-factorial tilt and the kernel squared norm \(1/K_m(t,t)\). Under Haar the same upper bound holds with a uniform factor \(1+o(1)\) for \(k=O(j)\): write \(\binom Nl\) as a sum over matched \(l\)-sets. Conditional on each set, the residual count is pointwise at most \((1+O(j^{-2}))\) times \(\mathrm{Poi}(\Lambda)\), as proved in the previous note. Also \(e_l(b)\le\lambda^l/l!\le\Lambda^l/l!\). This comparison takes place before expanding any signed coefficients.

For an overflow cutoff \(J>j\) and \(1\le h\le\min(d,J)\), add the majorant \(\binom Nh/\binom Jh\) and sum \(S_k\) over \(j\le k<J\). The overflow has Haar mean at most \(\lambda^h(J-h)!/J!\). In particular \(d<J\) is not an obstruction: the tail estimate is normalized at \(J\), not at \(d\).

## 2. The local arcsine spectral measure gives positive leverage

With \(P_i=\sqrt{\Lambda^i i!}\,p_i\), the explicit expansion
\[
 \frac{P_i(t)}{(-\Lambda)^i}
  =\sum_{r=0}^{\min(i,t)}
       \binom ir\binom tr r!(-\Lambda)^{-r}
\]
is symmetric in \(i,t\). Consequently \(w(t)p_i(t)^2=w(i)p_t(i)^2\). Hence \(L_m(t)\) is the distribution function at \(m\) of the spectral measure at coordinate \(t\) of the Charlier Jacobi recurrence. The multiplication-by-\(y\) diagonal is \(i+\Lambda\), and its off-diagonals are \(\sqrt{\Lambda(i+1)}\) and \(\sqrt{\Lambda i}\). This follows directly from the previous generating function, or the [Charlier recurrence](https://dlmf.nist.gov/18.22).

Suppose \(t/\Lambda\to\tau>0\). Divide the recurrence operator by \(\Lambda\). The \(r\)-th moment at \(t\) is a finite sum over recurrence walks of length \(r\) starting and ending at \(t\). On each fixed neighborhood the diagonal tends to \(1+\tau\) and both off-diagonals to \(\sqrt{\tau}\), so all moments tend to those of
\[
  1+\tau+2\sqrt{\tau}\cos\Theta,\qquad \Theta\sim{\rm Unif}[0,2\pi].
\]
Bounded second moments give tightness, bounded higher moments allow passing each fixed moment to a weak limit, and the compactly supported limiting law is moment-determinate. This proves weak convergence. Thus the leverage has a positive limiting lower bound whenever \(m/\Lambda\) is separated above \((\sqrt{\tau}-1)^2\). The lower bound for a compact family of \(\tau>0\) with uniform separation follows by taking convergent subsequences. Only this local spectral measure is used, not a global zero-density approximation.

For a target \(k/\lambda\to x>1\), the least scaled total degree allowed by that spectral edge, in the closure of the strict region, is
\[
 D_*(x)=\min_{0<\tau\le x}\{x-\tau+2(\sqrt{\tau}-1)^2\}
       =
 \begin{cases}
   2(\sqrt{x}-1)^2,&x\le4,\\
   x-2,&x\ge4.
 \end{cases}
\]
The optimizer is \(\tau=\min(x,4)\). Thus one can choose \(t=\min(k,\lfloor4\Lambda\rfloor)\), \(l=k-t\), and \(m=\lfloor(d-l)/2\rfloor\).

## 3. Explicit admissible degrees

Let \(c=1/\alpha\), choose constants \(C>c\), \(D>D_*(C)\), and use \(J=\lceil C\lambda\rceil\), \(d=\lceil D\lambda\rceil\). Since \(D_*\) increases for \(x>1\), every occupancy \(j\le k<J\) has leverage bounded away from zero by the preceding uniform argument. The sum of the corresponding Haar costs is \(O(\mu_B)\), where \(\mu_B=\Pr_{\rm Haar}(N\ge j)\sim e^{-\lambda}\lambda^j/[(1-\alpha)j!]\). Take \(h=\min(d,\lfloor J-\Lambda\rfloor)\), and write \(H=\min(D,C-1)\). By Stirling, the exponential rate of the overflow mean divided by \(\mu_B\) is at most
\[
 F(C,H;c)=1-c+c\log c+(C-H)\log(C-H)-C\log C+H.
\]
Thus the uniform upper bound holds as soon as \(D>D_*(C)\) and \(F(C,H;c)<0\). This is a **sufficient region**, not an optimality claim across all polynomials or cutoffs.

For \(c=2\), take \(C=7/3\), \(D=14/25\). The spectral inequality follows from \((229/150)^2<7/3\). Here \(H=D\) and the overflow rate lies strictly between \(-0.015\) and \(-0.014\), as certified by the rational log series in the replay. This yields the degree in the headline.

For a simpler guarantee at every fixed \(c>1\), take \(J=j+\lceil A\log\lambda\rceil\), with \(A>1/(2|\log\alpha|)\), and \(d=h=\lfloor J-\Lambda\rfloor\). There is strict leverage margin since \(c-1>D_*(c)\). In the tail estimate the missing order \(J-h=\Lambda+O(1)\) yields
\[
 \frac{\lambda^h(J-h)!/J!}{e^{-\lambda}\lambda^j/j!}
 =O(\sqrt{\lambda})\prod_{r=j+1}^{J}\frac{\lambda}{r}=o(1).
\]
This proves degree \(j-\lambda+O(\log j)\) with bounded relative cost, including banks whose occupancy threshold is much greater than the load.

## 4. Uniform integer boundary

By Cauchy–Schwarz and Bessel at a Poisson atom,
\[
 \left|\frac{K_m(t,i)}{K_m(t,t)}\right|^2
 \le \frac{K_m(i,i)}{K_m(t,t)}
 \le \frac{w(t)}{L_m(t)w(i)}.
\]
For integer \(0\le i\le d=O(j)\), \(w(i)\ge e^{-O(j)}\). Leverage is bounded below throughout the needed range. Thus every Boolean finite-difference coefficient of a residual square is at most \(e^{O(j)}\) in magnitude; the factor \(\binom kl^{-1}\) only reduces it. With \(O(j)\) layers, the sum of absolute coefficients in match-subset monomials is at most \(e^{O(j)}|B|^d\). This argument counts every monomial rather than imposing a common period. CRT gives at most one integer count error per monomial, so the occupancy count through \(X\) is
\[
 O(\mu_B X)+e^{O(j)}|B|^d ,
\]
uniformly in phases. Replacing the startup threshold in the [activated-bank criterion](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md) by the new coefficient bound divided by \(\mu_B\) is valid because that proof needs only a uniform constant times \(\mu_B\) for the summable late-bank tail. It does not require the Haar majorant to be asymptotically exact. For the half-load choice, the coefficient of \(\log|B|\) in the sufficient log-startup drops from roughly \(4\lambda\) in the endpoint-square construction to \(0.56\lambda\).

### Exact finite replay

This checks the rational signs in the explicit parameters, 676 duality identities, and 111 pointwise/Boolean expansion identities, including majorants of degree below the occupancy being tested. The arcsine and infinite-bank conclusions are proved above, not inferred from this replay.

~~~js
function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a;}
const R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}
 const g=gcd(a,b);return [a/g,b/g];};
const add=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const mul=(x,y)=>R(x[0]*y[0],x[1]*y[1]);
const div=(x,y)=>R(x[0]*y[1],x[1]*y[0]);
const neg=x=>[-x[0],x[1]];
const lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
const eq=(x,y)=>x[0]*y[1]===y[0]*x[1];
const pow=(x,k)=>R(x[0]**BigInt(k),x[1]**BigInt(k));
const C=(n,k)=>{if(k<0||k>n)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n+1-i)/BigInt(i);return b;};
const fact=n=>{let b=1n;for(let i=1;i<=n;i++)b*=BigInt(i);return b;};
function logBounds(a,b){
 const u=R(a-b,a+b), terms=12;
 let v=R(0);
 for(let i=0;i<terms;i++)v=add(v,div(mul(R(2),pow(u,2*i+1)),R(2*i+1)));
 const e=div(mul(R(2),pow(u,2*terms+1)),
             mul(R(2*terms+1),add(R(1),neg(pow(u,2)))));
 return [v,add(v,e)];
}
const [l2,u2]=logBounds(2,1),[lc,uc]=logBounds(7,3),[lh,uh]=logBounds(133,75);
const F=(s,t,v)=>add(R(-11,25),add(mul(R(2),s),add(mul(R(133,75),t),neg(mul(R(7,3),v)))));
if(!(lt(R(-15,1000),F(l2,lh,uc))&&lt(F(u2,uh,lc),R(-14,1000))))throw Error("tail sign");
if(!lt(pow(R(229,150),2),R(7,3)))throw Error("spectral edge");
function P(n,y,L){
 let v=0n;
 for(let k=0;k<=Math.min(n,y);k++)
   v+=C(n,k)*C(y,k)*fact(k)*(-L)**BigInt(n-k);
 return v;
}
function K(m,t,y,L){
 let v=R(0);
 for(let k=0;k<=m;k++)v=add(v,R(P(k,t,L)*P(k,y,L),L**BigInt(k)*fact(k)));
 return v;
}
let dual=0,major=0;
for(const L of [1n,2n,3n,5n])for(let x=0;x<=12;x++)for(let y=0;y<=12;y++){
 if(P(x,y,L)*(-L)**BigInt(y)!==P(y,x,L)*(-L)**BigInt(x))throw Error("duality");
 dual++;
}
for(const [L,j,A,d] of [[2n,6,8,3],[3n,5,8,4],[5n,8,10,4]]){
 const coeff=Array.from({length:d+1},()=>R(0));
 for(let k=j;k<A;k++){
   const t=Math.min(k,4*Number(L)),l=k-t,m=Math.floor((d-l)/2);
   const norm=K(m,t,t,L);
   if(!eq(div(K(m,t,t,L),norm),R(1)))throw Error("anchor");
   for(let h=0;h<=2*m;h++){
     let D=R(0);
     for(let i=0;i<=h;i++){
       const z=pow(div(K(m,t,i,L),norm),2);
       D=add(D,mul(R(((h-i)%2?-1n:1n)*C(h,i)),z));
     }
     coeff[l+h]=add(coeff[l+h],mul(R(C(l+h,l),C(k,l)),D));
   }
 }
 coeff[d]=add(coeff[d],R(1n,C(A,d)));
 for(let n=0;n<=36;n++){
   let v=R(C(n,d),C(A,d));
   for(let k=j;k<A;k++){
     const t=Math.min(k,4*Number(L)),l=k-t,m=Math.floor((d-l)/2);
     if(n>=l)v=add(v,mul(R(C(n,l),C(k,l)),pow(div(K(m,t,n-l,L),K(m,t,t,L)),2)));
   }
   const w=coeff.reduce((s,a,i)=>add(s,mul(a,R(C(n,i)))),R(0));
   if(!eq(v,w)||lt(v,R(Number(n>=j))))throw Error("CRT expansion");
   major++;
 }
}
console.log({dual,major});
~~~
