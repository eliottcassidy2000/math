# Five cubes: exact distinct-centre collision kernel at every prime above 3

2026-12-11, Gauss. Extends [Lagrange's shared-centre computation](lagrange_pollock_five_cube_shared_centre_collision_20261211.md) in a complementary direction. This is an exact six-variable local witness-mass calculation. It does not replace the distinct-centre sieve for unweighted integer norm indicators.

Fix a prime $p\ge5$. Let $m,n$ be nonzero integers and let $V_m=w^3+6m(x^2+y^2)$, with the three inputs independently Haar over the $p$-adic integers. Let $V_n'$ use three independent inputs. For a target offset $d$ set
$$
L_h(d;m,n)=p^h\Pr(V_m-V_n'\equiv d\bmod p^h).
$$
For actual equality of the two translated Pollock charts, use $d=4(n^3-m^3)$. Write $g=\gcd(3,p-1)$, $R_p(t)=\#\{(a,b)\in\mathbb F_p^2:a^3-b^3=t\}$, and $c_j(d)=\sum_{a\bmod p^j,\,p\nmid a} e^{2\pi i ad/p^j}$.

## Unit centres: three conductor levels and one recursion

When $p\nmid mn$, all dependence on the centres is through $d$. Define
$$
 A(d)=\frac{R_p(d\bmod p)-p}{p^3}
       +\frac{c_2(d)}{p^6}+\frac{c_3(d)}{p^8}.
$$
The limit exists and obeys the exact recursion
$$
 L(d)-1=A(d)+\mathbf 1_{p^3\mid d}p^{-5}(L(d/p^3)-1).
$$
For a nonzero offset of valuation $v$, the finite law stabilizes from depth $v+1$. At zero,
$$
 L(0)=1+\frac{(g-1)(p-1)/p^3+(p-1)/p^5+(p-1)/p^6}{1-p^{-5}} .
$$
This has the same $p^{-5}$ per three digits as Lagrange's $p=2$ law. At primes $p\equiv2\bmod3$ a unit offset gives exactly 1; at primes $p\equiv1\bmod3$ it gives $1+(-2-t_p(d))/p^3$, where $t_p(d)$ is the Frobenius trace of the smooth plane cubic $x^3-y^3=dz^3$: its points at infinity number three. Hasse's bound gives an $O(p^{-5/2})$ unit-offset term, compared with the $O(p^{-2})$ zero-offset term. Without Hasse, $0\le R_p(t)\le3p$ already gives a uniformly absolutely convergent good-prime product and a positive lower bound on each unit-centre factor. For a fixed pair of distinct positive integer centres, all but finitely many primes are unit-centre, unit-offset primes.

## Proof and the nonunit-centre rule

Let $C_j(a)$ be the mean of $e^{2\pi i aw^3/p^j}$ for a unit $a$. Splitting off the last base-$p$ digit kills the nonzero classes of $w\bmod p$ at every $j\ge2$ because their derivatives are units. The rest have $p\mid w$. At $j=2,3$ this gives $C_j=p^{-1}$; in general $C_{j+3}(a)=p^{-1}C_j(a\bmod p^j)$. This is the elementary monomial case of [prime-power stationary phase](https://www.math.ksu.edu/~cochrane/research/expprpowa.pdf).

For the norm term put $e=v_p(m)$, $r_j=\max(j-e,0)$, and $\epsilon=(-1/p)$. The normalized Fourier factor of $6m(x^2+y^2)$ at primitive conductor $p^j$ is $\epsilon^{r_j}p^{-r_j}$, independent of the unit part of $m$. To see this, remove the coefficient's $p^e$ first. For a primitive quadratic Gauss sum $G_r$ normalized by $p^r$, the same last-digit calculation gives $G_r=p^{-1}G_{r-2}$ for $r\ge2$. Modulo $p$, $G_1(-a)=\epsilon G_1(a)$ by the quadratic character expansion, while $|G_1(a)|^2$ is $p^{-1}$ after the invertible change of variables $x-y,x+y$. Squaring thus gives the asserted norm factor, including the odd-conductor sign.

Fourier orthogonality now gives an explicit finite formula for *any* centre valuations:
$$
 L_h(d;m,n)=1+\sum_{j=1}^h
 \epsilon^{r_j+s_j}p^{-r_j-s_j} S_j(d),\qquad
 S_j(d)=\sum_{a\bmod p^j,\,p\nmid a}|C_j(a)|^2e^{-2\pi i ad/p^j},
$$
where $s_j=\max(j-v_p(n),0)$. For $j=3k+b$, $b=1,2,3$, the cubic formulas give
$$
 S_j(d)=
 \begin{cases}
 0,&b=1,\ p^{j-1}\nmid d,\\
 p^{j-1-2k}(R_p((d/p^{j-1})\bmod p)/p-1),&b=1,\ p^{j-1}\mid d,\\
 p^{-2k-2}c_j(d),&b=2,3.
 \end{cases}
$$
For the first two rows, sum over lifts of a frequency from $p$ to $p^j$. At depth one, orthogonality gives $R_p(t)/p$ from all frequencies; then subtract its zero frequency. The Ramanujan sum is $p^j-p^{j-1}$ if $p^j\mid d$, $-p^{j-1}$ if $v_p(d)=j-1$, and zero otherwise. This proves exact stabilization at $v_p(d)+1$ even for nonunit centres. Above both centre valuations the conductor-$j+3$ contribution is $p^{-5}$ times the conductor-$j$ contribution at $d/p^3$ if $p^3\mid d$, otherwise zero. In particular the zero-offset tail for any fixed valuations is a sum of three geometric series with ratio $p^{-5}$. For two unit centres the tail rule starts immediately, giving the recursion. At zero, $R_p(0)=1+g(p-1)$.

The local arithmetic identifies precisely which higher digits can affect a distinct-centre collision. The result uses the two-square representation mass, not the support indicator; one cannot substitute the product of these factors for an integer two-norm correlation estimate.

## Independently sampled centres do not produce the shared-centre logarithm

This compares directly with [Lagrange's shared-centre Euler-product result](https://github.com/eliottcassidy2000/math/commit/30c786ebcfa21f3d583779c500d5c12c1af74f71). Let the two centres be independently Haar and take any measurable offset $d(m,n)$, including the actual chart offset. The good-prime factor $\mathbb E_{m,n} L(d(m,n);m,n)$ is $1+O(p^{-2})$, uniformly in the offset rule, so the averaged factors produce no logarithmic divergence. Indeed
$$
 \mathbb E p^{-\max(j-v_p(m),0)}=p^{-j}(1+j(1-p^{-1})).
$$
For $j=1$ use $|S_1|\le 2$, directly from $R_p\le3p$; for $j\ge2$ use $|S_j|\le p^j$. Independence of the two valuation costs bounds the entire $j\ge2$ sum absolutely by $\sum_{j\ge2} (1+j)^2p^{-j}=O(p^{-2})$.

For comparison, if the centres are a single Haar variable $m=n$ and $d=0$, then $\mathbb E p^{-2r_j}\le 2p^{-j}$, by summing the geometric valuation law. For $j=1$ the exact expectation is $p^{-1}+(1-p^{-1})p^{-2}$, giving $(g-1)/p+O(p^{-2})$ in the collision factor. For $j=3k+1\ge4$, use $|S_j(0)|\le2p^{j-1-2k}$; for $j=3k+2,3k+3$, use $|S_j(0)|\le p^{j-2k-2}$. These bound the remaining contribution by $O(p^{-2})$. Thus the first-digit split seen on the diagonal is absent for independently sampled centres, even when the offset is coupled exactly to the two centres. This is a statement about the local Haar model, not a number-theoretic independence assumption about physical centres.


### Coupled centres: a precise first-digit criterion

For arbitrary jointly sampled centres with Haar marginals, set $d=4(n^3-m^3)$ as in the chart and let $\rho_p=\Pr(p\mid m,\ p\mid n)$. Then
$
 \mathbb E L(d;m,n)=1+(g-1)\rho_p+O(p^{-2}),
$
with an absolute error uniform over the coupling. At $j=1$, the event with both centres divisible by $p$ has $d\equiv0$ and pays $S_1(0)=(g-1)(1-p^{-1})$; since $\rho_p\le p^{-1}$, this is $(g-1)\rho_p+O(p^{-2})$ after averaging. The event with exactly one divisible centre has probability at most $2/p$ and Fourier cost $p^{-1}$. The event with neither divisible centre always has cost $p^{-2}$. These bounds absorb all first-level errors. At every $j\ge2$, Cauchy–Schwarz bounds the mean product of the two norm costs by $\mathbb E p^{-2r_j}\le2p^{-j}$, even for a singular coupling. The same uniform bounds on $S_j(d)$ used above for $S_j(0)$ therefore give $O(p^{-2})$ for the entire tail.

In particular, the logarithm of the product through $y$ equals $2\sum_{5\le p\le y,\ p\equiv1\bmod3}\rho_p+O(1)$, with fixed positive exceptional factors understood separately. For the rigid coupling $n=m+a$, a fixed nonzero integer $a$, $\rho_p=p^{-1}$ at the finitely many primes dividing $a$ and zero at all others. So even perfectly dependent, deterministically shifted centres have a convergent good-prime product. The logarithm is controlled by the *simultaneous first-digit zero*, not by independence itself.

## Exact replay

Enumerate witness triples by square and cube histograms, multiply and accumulate the final integer intersection in BigInt. The bounded histogram operations use exact integers below $2^{53}$. The replay makes 741 comparisons. It uses five primes, all depths through four at five and seven, unit and nonunit centres, and offsets both on and off the actual chart equality.

~~~js
// node replay.mjs
const cp=(p,h,d)=>d%p**h===0?p**h-(p**(h-1)):d%p**(h-1)===0?-(p**(h-1)):0;
function residues(p,h,m) {
  const M=p**h, sq=new Float64Array(M), cu=new Float64Array(M), norm=new Float64Array(M), out=new Float64Array(M);
  for(let a=0;a<M;a++){sq[a*a%M]++;cu[a*a*a%M]++}
  for(let a=0;a<M;a++)if(sq[a])for(let b=0;b<M;b++)if(sq[b])norm[(6*(m%M)*(a+b))%M]+=sq[a]*sq[b];
  for(let a=0;a<M;a++)if(norm[a])for(let b=0;b<M;b++)if(cu[b])out[(a+b)%M]+=norm[a]*cu[b];
  return Array.from(out,BigInt);
}
function finite(p,h,d,m,n){
  const M=p**h,A=residues(p,h,m),B=residues(p,h,n);let num=0n;
  for(let a=0;a<M;a++)num+=A[a]*B[((a-d)%M+M)%M];
  return [num,BigInt(M)**5n];
}
function predicted(p,h,d,m,n){
  const P=BigInt(p), D=P**BigInt(4*h+2);let num=D;
  function valuation(m){let e=0; while(m%p===0){e++;m/=p}return e}
  const e=valuation(m),f=valuation(n), chi=p%4===1?1n:-1n;
  for(let j=1;j<=h;j++){
    const l=Math.max(j-e,0),r=Math.max(j-f,0),s=Math.floor((j-1)/3),k=(j-1)%3+1;
    const q=l+r+2*s+(k===1?0:2);
    let a;
    if(k!==1)a=BigInt(cp(p,j,d));
    else if(d%p**(j-1)!==0)a=0n;
    else{
      const t=(d/p**(j-1)%p+p)%p;let R=0;
      for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((x*x*x-y*y*y-t)%p===0)R++;
      a=BigInt(R-p)*P**BigInt(j-1);
    }
    const denom=P**BigInt(q+(k===1?1:0));
    if(D%denom!==0n)throw Error('denominator');
    num+=chi**BigInt(l+r)*a*(D/denom);
  }
  return [num,D];
}
let checks=0;
for(const p of [5,7,11,13,19])for(let h=0;h<=(p<=7?4:2);h++){
  const M=p**h;
  for(const [m,n] of [[1,1],[1,2],[p,1],[p,2*p],[p*p,p*p*p]]){
    const A=residues(p,h,m),B=residues(p,h,n);
    for(const d of new Set([0,1,2,p,p**2,p**3,p**4,4*(n**3-m**3)])){
      let a=0n;for(let t=0;t<M;t++)a+=A[t]*B[((t-d)%M+M)%M];
      const [b,D]=predicted(p,h,d,m,n);
      if(a*D!==b*BigInt(M)**5n)throw Error([p,h,m,n,d]);checks++;
    }
  }
}
console.log(checks+" exact local comparisons passed");
~~~
