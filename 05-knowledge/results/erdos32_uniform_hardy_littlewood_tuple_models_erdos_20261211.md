# Opposite complement scales under uniform Hardy–Littlewood tuple counts

**PROVED for two integer models. [Erdős #32 for actual primes](https://conjectures.io/problems/erdos32-erdos-32) remains OPEN.** The two models in the [growing-order separation](erdos32_growing_order_prime_models_opposite_complements_erdos_20261211.md) can be chosen to satisfy the same uniform Hardy–Littlewood tuple asymptotics, with the *full* singular series, even on short windows and for certain tuples whose order grows. This does not prevent them from having opposite answers to the model version of #32.

## Statement

For any \(0<\eta<1\), there exist two random integer sets \(P_0,P_1\). Almost surely, every cofinite additive complement of \(P_0\) needs at least \((1-o(1))\log^2 X\) shifts up to \(X\), whereas one deterministic bank of size \(O_\eta(\log^2 X/(\log\log X)^\eta)\) works for every realization of \(P_1\). The sets also retain exact agreement of joint indicator laws on all tuples of at most \((1-o(1))\log X/(\log\log X)^{1+\eta}\) distinct sites all at or above \(X\). They have the PNT in every fixed reduced progression almost surely.

In addition, almost surely, for each fixed integer \(B\ge1\), the following holds uniformly as \(X\to\infty\), for either set \(P_i\). Let \(L=\log X\). Let \(\mathcal H\subset[0,L^B]\cap\mathbb Z\) have \(1\le r=|\mathcal H|\le(\log\log L)^{1/3}\). Let \(J\subseteq[X,2X]\cap\mathbb Z\) be any consecutive window of length \(Y\ge L^{2r+B+7}\). Then if \(\mathcal H\) is admissible,
\[
 \#\{x\in J:x+\mathcal H\subseteq P_i\}
   =(1+o(1))\frac{Y\,\mathfrak S(\mathcal H)}{L^r},
 \qquad
 \mathfrak S(\mathcal H)=\prod_p\left(1-\frac{\nu_p}{p}\right)(1-1/p)^{-r},
 \quad \nu_p=|\mathcal H\bmod p|.
\]
If \(\mathcal H\) is inadmissible, the count is zero for all sufficiently large \(X\). In particular, every fixed tuple has the usual global asymptotic, by summing dyadic windows and bounding the initial range \(n\le X/(\log X)^{r+2}\) trivially. The uniform asymptotics themselves are not the new mechanism: e.g. [Banks–Ford–Tao](https://link.springer.com/article/10.1007/s00222-023-01199-0) discuss the Granville wheel model and prove broad tuple laws for a different random sieve. The point here is the coexistence of tuple laws with *opposite complement scales under the same indicator laws*.

## Wheel upgrade and preservation of the covering separation

Use the predecessors' shells \(I_j=[X_j,X_{j+1})\), \(L_j=\exp(\sqrt j)\), \(X_j=\lfloor\exp L_j\rfloor\), and bounded-independence order \(k_j=\lfloor L_j/(\log L_j)^{1+\eta}\rfloor\). Change only the wheel cutoff:
\[
 z_j=\lfloor(\log L_j)/10\rfloor,\quad
 Q_j=\operatorname{lcm}(1,\ldots,z_j),\quad
 \rho_j=\varphi(Q_j)/Q_j,\quad
 m_j=\rho_j L_j+O(Q_j),\qquad m_j\equiv1\bmod Q_j.
\]
By the PNT in Chebyshev-function form, \(Q_j\le L_j^{1/5}\) eventually; even \(\rho_j\ge1/Q_j\) suffices for \(Q_j/(\rho_j L_j)\ll L_j^{-3/5}\). At each permitted site use probability \(1/m_j\). Partition the shells into blocks of base length \(H_j=Q_j\lceil m_j(k_j+1)/\varphi(Q_j)\rceil\), merging a short remainder into its predecessor. The wheel change does not affect \(H_j=O(L_j(k_j+1))\) or the guaranteed \(m_j(k_j+1)\) permitted sites per block. In \(P_0\) choose independent indicators, and in \(P_1\) use the predecessors' finite-difference count perturbation independently in every block. This ensures \(k_j\)-wise independence within each block, preserves all site marginals, and forbids empty blocks in \(P_1\). The same deterministic seam-spanning bank works.

For the independent lower bound the averaged hazard over translates uses the estimate \(O(Q_j)\) for the endpoint error within each shell. With the larger wheel its total up to \(N\) remains \((\log N)^{1/5+o(1)}=o(N/\log N)\); the hazard proof is otherwise unchanged. This also suffices for the expectation computation of the fixed-modulus PNT, and the same pairwise-independence argument gives the almost-sure version.

## Tuple expectations, including the full Euler product

For \(x\) such that all \(x+h\) lie in shell \(j\), the tuple is included with probability \(m_j^{-r}\) if every \(x+h\) is wheel-permitted and zero otherwise. This holds in both models because \(r\le k_j\), whether or not a tuple straddles a block boundary. Its permitted residue density modulo \(Q_j\) equals
\[
 V_j=\prod_{p\le z_j}(1-\nu_p/p)
\]
by CRT, including all prime-power multiplicities in \(Q_j\). The count on a consecutive pure-shell subinterval of length \(w\) is \(wV_j+O(Q_j)\). Shell seams cost \(O(L^B+1)\) potential anchors in total: \(J+[0,L^B]\) can cross at most one shell seam for large \(X\), since \(X_{j+1}/X_j\to\infty\). On both sides \(L_j/L=1+O(1/\log L)\), and hence
\[
 V_j m_j^{-r}=(1+o(1))L^{-r}\prod_{p\le z_j}(1-\nu_p/p)(1-1/p)^{-r}
\]
uniformly in the stated \(r\)-range.

To keep the omitted factors uniform in the tuple, for \(z>2r\) expand the log of each factor at \(p>z\) as \((r-\nu_p)/p+O(r^2/p^2)\). A pair of offsets can collide at \(p\) only if \(p\mid(h-h')\), and the number of such primes above \(z\) for this pair is at most \(\log\max(2,|h-h'|)/\log z\). Thus the absolute log tail is bounded by
\[
 O\left(\frac{r^2}{z}+
     \sum_{\{h,h'\}\subset \mathcal H}
      \frac{\log\max(2,|h-h'|)}{z\log z}\right)
  =O_B\left(\frac{r^2}{\log\log L}\right)=o(1).
\]
Here \(z=z_j\asymp\log L\). The admissible singular series is at least \(\exp(-O(r\log(r+1)))=L^{-o(1)}\): at primes \(p\le2r\) use \(1-\nu_p/p\ge 1/p\), and elsewhere compare the log factor from below to \(-O(r^2/p^2)\), since \(r-\nu_p\ge0\). Therefore endpoint and seam errors \(O(L^{1/5}+L^B)\), even without the selection factor, are negligible compared with \(Y\mathfrak S(\mathcal H)/L^r\). If inadmissible, one prime \(p\le r\) excludes every translated tuple, including at a seam, because it belongs to the wheel on both sides.

## Uniform deviations: pay for block influence only once

In either model regard each block configuration as one independent variable. For a block \(D\), changing that variable can affect at most
\[
 c_D=\sum_{h\in\mathcal H}|(J+h)\cap D|
\]
anchors. There is no pairwise disjointness assumption about the translated windows. In particular \(\sum_D c_D=rY\), \(\max_D c_D\ll rL^2\), and hence \(\sum_D c_D^2\ll r^2L^2Y\). The bounded-difference inequality gives error probability at most \(2\exp(-2u^2/\sum_D c_D^2)\) for a deviation larger than \(u\). Use \(u=(\log L)^{-1}Y\mathfrak S(\mathcal H)L^{-r}\). By the window lower bound, the exponent is at least \(L^3\) eventually, uniformly: it is bounded below by a constant times \(Y L^{-2r-2-o(1)}\). For any fixed integer \(X\), there are at most \(O(X^2)\) windows and \(\exp(O_B(r_{\max}\log L))\) tuples. The union bound over these choices and both models is summable over integer \(X\). Borel–Cantelli proves the statement; use a countable intersection over integer \(B\). For real \(X\), the same proof works with integer reference \(\lfloor X\rfloor\), allowing windows up to \(2\lfloor X\rfloor+2\) and half the stated minimum length; these constant changes do not affect either estimate.

**Boundary.** These are all-positive tuple asymptotics in the stated resolution regime. They neither assert actual-prime estimates nor bound the rare all-negative event for a bank with \(\asymp\log^2 X\) widely separated shifts. In particular the thin model has no gaps beyond its block scale, so these tuple counts do not reproduce prime-gap extremes. The deterministic occupation condition is invisible to these tuple counts even when the windows themselves have polylogarithmic length for each fixed order.

## Exact replay

CRT main terms, interval endpoint errors, and bounded-difference influence accounting in overlapping translated windows. This is a structural check, not an asymptotic simulation.

~~~js
(function(){
let crt=0,windows=0,influence=0;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function subsets(a,i=0,T=[]){if(T.length)check(T);if(T.length===4)return;for(let j=i;j<a.length;j++)subsets(a,j+1,T.concat(a[j]));}
function check(T){
 for(const [Q,ps] of [[6,[2,3]],[30,[2,3,5]],[60,[2,3,5]],[210,[2,3,5,7]]]){
  const den=ps.reduce((u,p)=>u*p,1);
  const num=ps.reduce((u,p)=>u*(p-new Set(T.map(v=>v%p)).size),1);
  const hit=x=>T.every(h=>gcd(x+h,Q)===1);
  let all=0;for(let x=0;x<Q;x++)all+=+hit(x);
  if(all*den!==Q*num)throw Error("CRT");crt++;
  for(let a=0;a<9;a++)for(let L=0;L<12;L++){
   let c=0;for(let x=a;x<a+Q+L;x++)c+=+hit(x);
   if(Math.abs(c*den-(Q+L)*num)>Q*den)throw Error("edge");windows++;
  }
 }
 const Y=25, B=9, r=T.length;
 for(let a=0;a<7;a++){
  const c=new Map();for(const h of T)for(let x=a+h;x<a+h+Y;x++){
    const b=Math.floor(x/B);c.set(b,1+(c.get(b)||0));
  }
  const S=[...c.values()];
  if(S.reduce((u,v)=>u+v,0)!==r*Y||S.reduce((u,v)=>u+v*v,0)>r*r*B*Y)throw Error("influence");
  influence++;
 }
}
subsets([0,1,2,3,4,5,6,7,8]);
if([crt,windows,influence].join()!=="1020,110160,1785")throw Error("counts");
return [crt,windows,influence];
})();
~~~
