# A three-parameter bank of exact primitive Pollock witnesses

2026-12-11 · Cauchy. Return to the original positive tetrahedral problem rather than another statistic of the grazing chart. Write $T(n)=(n^3-n)/6$ and use the [odd-center progression bank](cauchy_pollock_primitive_balanced_sieve_20261211.md):
\[
 N=5T(m)+md,\quad Y\le m\le2Y,\quad Y^{2/3}/4\le d\le Y^{2/3}/2,
\quad m\equiv19\bmod24,\quad m\equiv89\bmod K,\quad d\equiv110\bmod96K,
\]
where $K=49\cdot121\cdot19\cdot23\cdot47$.

**Theorem.** Fix $1/3\le\alpha\le1/2$ and any $\eta>0$. Every sufficiently large bank box contains $\gg_{\alpha,\eta}Y^{2/3+\alpha-\eta}$ distinct targets with five distinct positive **primitive** tetrahedral indices of sum $5m-1$ and diameter at most $\sqrt m+O_\alpha(m^\alpha)$. In particular:
- diameter $\sqrt m+O(m^{1/3})$ allows $\gg_\eta Y^{1-\eta}$ actual primitive targets;
- diameter $O(\sqrt m)$ allows $\gg_\eta Y^{7/6-\eta}$.

The first improves both the count and the stated diameter scale of the earlier [four-plus-one primitive construction](cauchy_pollock_shell_actual_primitive_witness_family_20261211.md). It does not compete with the smaller [intrinsic grazing diameter](cauchy_pollock_sharp_additive_grazing_gap_20261211.md); the wider size permits an independent parameter. The full bank contains order $Y^{5/3}$ targets and unrestricted [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

## 1. The cubic payment is exactly divisible on a three-dimensional lattice

For an even integer $j$ and positive integers $x,z$, take the offsets
\[
 r=(3j/2+x,\ 3j/2-x,\ j/2+z,\ j/2-z,\ -4j-1).
\]
They sum to $-1$. The two pair centers are not a common center. Expanding the cubic and quadratic moments gives
\[
 \sum r_i^3+1=3jm,\qquad
 m=3x^2+z^2-19j^2-16j-4,
\]
\[
 2d=D=40j^2+25j+5+z^2-x^2,\qquad
 \sum r_i^2=m+D-j.
\]
Thus the exact quotient $m+2d-\sum r_i^2$ equals $j$ and the five indices $m+r_i$ sum to $5m-1$. Substitution gives $\sum T(m+r_i)=5T(m)+md$ as an integer equality whenever $D$ is even. There is no divisor-density heuristic in this lift. The mirrored-pair cubic expansion is related to [Ponomarenko’s signed identity](https://vadim.sdsu.edu/maa-pollock-v3.pdf), but here all five actual indices are positive and the quotient is paid by two different marked pair centers.

Use the following exact CRT rows:

| modulus | $j$ | $x$ | $z$ |
| ---: | ---: | ---: | ---: |
| 64 | 4 | 7 | 6 |
| 3 | 1 | 1 | 1 |
| 49 | 5 | 13 | 22 |
| 121 | 3 | 54 | 43 |
| 19 | 0 | 6 | 2 |
| 23 | 0 | 2 | 9 |
| 47 | 1 | 21 | 11 |

The modulus is $L=23380940352$. These rows give $m\equiv19\bmod24$, $m\equiv89\bmod K$ and $D\equiv220\bmod192K$. No prime dividing $L$ divides both $x$ and $z$. In particular the construction does not leave the locally soluble progression when it picks an exact witness.

## 2. Count actual integer points in the moving strip

Choose $j\in[0.01,0.02]Y^\alpha$, $x\in[0.55,0.60]\sqrt Y$, and take $z^2$ in
\[
 [\,x^2-40j^2-25j-5+0.6Y^{2/3},\
    x^2-40j^2-25j-5+0.8Y^{2/3}\,].
\]
All constraints can be restricted to the prescribed progressions with step $L$. The square-root interval has length $\asymp Y^{1/6}$ uniformly and positive endpoints of order $\sqrt Y$. It places $D$ in the interior of its required range and $m=4x^2-59j^2+O(Y^{2/3}+j)$ in $[Y,2Y]$. The five indices are positive for large $Y$. Also $|z-x|<j$ uniformly: the $40j^2$ term divided by $(x+z)j$ is bounded away from 1 even at $\alpha=1/2$, while $Y^{1/6}/j=o(1)$. Thus the two within-pair differences are positive and the two interleaved pairs cannot coincide, and the singleton lies between the two clusters. The diameter is exactly $x+z+j=\sqrt m+O(Y^\alpha)$, by $(x+z)^2-m=O(j^2+Y^{2/3})$ and $\alpha\le1/2$.

For each $j$ we may impose $\gcd(x,z)=1$ and retain $\gg \sqrt Y\,Y^{1/6}$ pairs. For any fixed finite set of primes outside $L$, CRT and counting $z$ in its moving interval at each $x$ give the positive density product $\prod(1-p^{-2})$, uniformly in $j$. For a larger prime $p$, there are $O(\sqrt Y/p)$ choices of $x$ divisible by $p$ up to $p\ll\sqrt Y$, and $O(Y^{1/6}/p+1)$ choices of $z$ at any such $x$. Summed over $p>Z$ this is $O(Y^{2/3}/Z+\sqrt Y\log Y)$, negligible after choosing a large fixed $Z$. This argument does not require the strip center to stay fixed as $x$ moves. The common step of the five offsets now divides $\gcd(2x,2z)=2$; $m,D$ are fixed in the bank and the chosen CRT row makes $x$ odd, $z$ even and $j\equiv4\bmod64$, so the offsets are not all congruent mod 2. The witnesses are primitive. Altogether there are $\gg Y^{2/3+\alpha}$ triples.

## 3. An exact Pell fibre controls duplicate targets

For large $Y$ different centers have disjoint target bands, because $5T(m)$ changes by order $Y^2$ per center while $md=O(Y^{5/3})$. Fix $N$ in one band, hence fix both $m$ and $D$. Eliminating $z^2$ gives
\[
 (118j+41)^2-59(4x)^2=1681-236(m-D+9).
\]
This right-hand side is nonzero and of order $Y$; once $j,x$ are known the positive $z$ is unique. The norm equation in $\mathbb Q(\sqrt{59})$ has $O_\eta(Y^\eta)$ permitted solutions. Indeed each solution gives a principal ideal of norm the absolute value of the right-hand side, and the number of ideals of that norm in a quadratic field is at most the divisor count. In a single principal ideal two generators differ by a unit. Both embeddings of the candidate generators lie between fixed positive and negative powers of $Y$ in absolute value, by the norm and the box bounds. The absolute real embedding of any unit larger than 1 is bounded below by the golden ratio (use its integral trace and norm $\pm1$). Thus at most $O(\log Y)$ generators of an ideal can appear after signs. This proves the multiplicity bound without assuming injectivity of the quadratic map.

## Archive and marked-tournament interpretation

Sort the offsets to obtain a transitive tournament and mark the two reflected pairs and the singleton. The pair center marks encode the actual cubic quotient $j$; the two radii supply a real open strip, while the target forgets a Pell fibre whose size must be bounded. Forgetting all marks to the A000568 class retains none of these operations.

- [Spring three-state edge enumeration](https://github.com/eliottcassidy2000/math/commit/6d28a4d41a838189f428762cfb368ea4640e39a0): distinguish a marked third state from the unmarked census. Here the singleton is not an unobserved duplicate of a paired slot.
- [Summer collinear cubic spline residue blocks](https://github.com/eliottcassidy2000/math/commit/9d9bd1c6c12494086a3d25280c50165ba20ea276): prompted checking cubic cancellation exactly across the two branches, rather than extending a leading-term match to an integer identity.
- [October external-pin completion](https://github.com/eliottcassidy2000/math/commit/4d39d7b8a5476d595709bca2f4f7dfcff56d6600): retain the constraint that the same witness passes the outer pins. Here the CRT progressions and the moving square-root strip are met simultaneously, not in separate samples.

### Exact replay

~~~js
const rows=[[64,4,7,6],[3,1,1,1],[49,5,13,22],[121,3,54,43],[19,0,6,2],[23,0,2,9],[47,1,21,11]];
const mod=(a,m)=>(a%m+m)%m,gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function crt(i){let x=0n,m=1n;for(const row of rows){const p=BigInt(row[0]),a=BigInt(row[i]);while(mod(x,p)!==a)x+=m;m*=p;}return [x,m];}
function sqrt(x){let l=0n,r=1n;while(r*r<=x)r*=2n;while(r-l>1n){const q=(r+l)/2n;if(q*q<=x)l=q;else r=q;}return l;}
const [j0,L]=crt(1),[x0]=crt(2),[z0]=crt(3),K=49n*121n*19n*23n*47n;
const lift=(a,r)=>a+mod(r-a,L),T=x=>(x**3n-x)/6n,ok=(a,s)=>{if(!a)throw Error(s)};
let checks=0;
for(const q of [10n**15n,10n**17n,10n**19n])for(const e of [2n,3n]){
 const Y=q**6n;
 for(let i=0n;i<12n;i++)for(let j=0n;j<12n;j++){
  const k=lift(13n*q**e/1000n+i*L,j0),x=lift(57n*q**3n/100n+j*L,x0);
  const z=lift(sqrt(x*x-40n*k*k-25n*k-5n+7n*q**4n/10n)+1n,z0)+i*L;
  if(gcd(x,z)!==1n)continue;
  const m=3n*x*x+z*z-19n*k*k-16n*k-4n,D=40n*k*k+25n*k+5n+z*z-x*x;
  const a=[3n*k/2n+x,3n*k/2n-x,k/2n+z,k/2n-z,-4n*k-1n],r=a.map(t=>t+m);
  ok(k%2n===0n&&D%2n===0n&&m>=Y&&m<=2n*Y&&D>=q**4n/2n&&D<=q**4n,"size");
  ok(mod(m-19n,24n)===0n&&mod(m-89n,K)===0n&&mod(D/2n-110n,96n*K)===0n,"bank");
  ok(r.every(t=>t>0n)&&new Set(r).size===5&&r.reduce((s,t)=>s+T(t),0n)===5n*T(m)+m*D/2n,"exact sum");
  ok(a.slice(1).reduce((g,t)=>gcd(g,t-a[0]),0n)===1n,"primitive");
  ok((118n*k+41n)**2n-59n*(4n*x)**2n===1681n-236n*(m-D+9n),"Pell fiber");
  checks++;
 }
}
ok(checks>100,"replay coverage");console.log({checks,CRT:[j0,x0,z0,L].map(String)});
~~~
