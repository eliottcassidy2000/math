# The noncanonical Type II Pell collisions are super-polylogarithmically sparse

Fix m≥4 and write D=mY−1. By the [terminal divisor involution](https://github.com/eliottcassidy2000/math/blob/c9c8327df8b1542a99493fe5bc7ccd95e2b54574/research/erdos_straus_terminal_residue_width_divisor_involution_and_pell_collisions.md), primitive witnesses are divisors of Y², the terminal residue reads \(-md\bmod D\), and each fiber has size at most two. Call a colliding pair **canonical** when its larger divisor is \(mY\) times its smaller one. The algebraic Pell collisions show that noncanonical pairs exist. The following proves that they almost never affect the row, without assuming primes on the Pell family.

**Theorem.** For each fixed m there is \(c_m>0\) such that the total number of noncanonical pairs over *all* rows \(Y\le X\), even before any prefix or primality filter, is
\[
 O_m\!\left(X\exp[-c_m(\log\log X)(\log\log\log X)]\right).
\]
In particular it is \(O_{m,A}(X/(\log X)^A)\) for every fixed A. A fortiori, this bounds the number of exceptional attainable rows. For all but that many rows the exact number of distinct eligible terminal classes is the eligible divisor count minus
\[
 \#\{d\mid Y/m : d\equiv-Y\bmod g\},\qquad
 g=\gcd(D,\operatorname{lcm}_{1\le v<Y}(mv-1)),
\]
where the count is zero when \(m\nmid Y\). The smaller half, its reflected half, and the actual retained overlap \(g\) remain distinct data.

## 1. Freeze the cofactor, not the modulus

Isolate an exterior prime \(P\Vert Y\) and write \(Y=Pu\). Every divisor of Y² is \(P^i b\) for \(0\le i\le2\) and \(b\mid u²\). In a collision order the P-exponents as \(i\le j\), not necessarily the sizes of the two divisors. Cancelling \(P^i\) modulo D and using \(muP=1\bmod D\) gives
\[
 D\mid (mu)^{j-i}b-c,\qquad b,c\mid u².
\]
The integer on the right depends on u and the two frozen divisors, **not on P**. It is zero only in these cases:
- \(j-i=0\) and \(b=c\): the two divisors were the same.
- \(j-i=1\) and \(c=mu b\): the two divisors have ratio \(mY\), exactly canonical.
- \(j-i=2\) cannot make it zero, since \((mu)^2 b>u²\ge c\).

Thus for fixed u, each noncanonical hit is supported on a divisor of one of at most \(3\tau(u²)^2\) nonzero integers of absolute size \(O_m((u+1)^4)\). A positive divisor D determines at most one P through \(D=muP-1\). This is a divisor bound, not a conjecture about primes represented by a Pell orbit.

## 2. Separate large-prime cofactors from smooth rows

Put \(L=\log X\), \(l=\log\log X\), and \(T=\exp(C L/l)\) with a sufficiently large constant C depending on m. Elementary divisor bounds give
\[
 \max_{1\le v\ll_m X^4}\tau(v)\le \exp(C_0 L/l).
\]
For completeness, split the primes of v at \(\sqrt L\): those below contribute \(O(\sqrt L\log L)\) to \(\log\tau(v)\), and those above have total multiplicity \(O(L/l)\), so their factors \(e+1\le2^e\) give the estimate.

If Y has any prime \(P>T\) with valuation one, choose one such P. Then \(u<X/T\), and the divisor bound from Section 1 captures at most \((X/T)\exp(3C_0L/l)\) possible rows, even if we allow every such P and count rows repeatedly. A row contributes at most \(\tau(Y²)\) pairs by the two-half injectivity, so their total is at most \(X\exp[-(C-4C_0)L/l]\). If Y instead has a large prime occurring to at least the second power, there are at most \(\sum_{P>T} X/P²\ll X/T\) such rows, with the same harmless divisor weight. It remains to count \(T\)-smooth rows with weight \(\tau(Y²)\).

For the smooth count write \(w=L/\log T=l/C\), and \(\sigma=1-\eta\), \(\eta=(\log w)/(2\log T)\). The [Rankin method](https://jtnb.centre-mersenne.org/article/JTNB_1993__5_2_411_0.pdf) applies with the multiplicative weight:
\[
 \sum_{\substack{Y\le X\\P^+(Y)\le T}}\tau(Y²)
 \le X^\sigma \prod_{\ell\le T}
 \frac{1+\ell^{-\sigma}}{(1-\ell^{-\sigma})^2}.
\]
The logarithm of the product is \(O(1+\sum_{\ell\le T}\ell^{-1+\eta})\), since \(\sigma\ge3/4\) for large X. Group primes in exponential bins \(e^j<\ell\le e^{j+1}\). Chebyshev's bound gives \(O(e^{\eta j}/j)\) per bin. Up to \(j=1/\eta\) this sums to \(O(\log\log T)\); afterwards use \(e^{\eta j}=O(\sqrt w)\) and the harmonic sum \(O(1+\log\log w)\). The product logarithm is therefore \(O(\log\log T+\sqrt w(1+\log\log w))=o(w\log w)\). In contrast \(X^\sigma=X\exp[-\tfrac12 w\log w]\). This proves the claimed total bound including the smooth rows, with no uniform prime theorem required.

## 3. Exact average consequence in the raw read

A raw canonical pair is uniquely specified by its smaller divisor \(d\mid Y/m\) if \(m\mid Y\). Eligibility, when imposed, checks only \(d\bmod g\), because \(mY\equiv1\bmod D\) and \(g\mid D\). Thus the raw total number of collisions through X is
\[
 \sum_{u\le X/m}\tau(u)+O_{m,A}(X/(\log X)^A)
 = \frac Xm\log(X/m)+(2\gamma-1)\frac Xm+O_{m,A}(X/(\log X)^A),
\]
using the elementary divisor hyperbola count. This gives a literal density-one replacement of the full collision computation by the shortcut. The asymptotic concerns raw rows; no claim is made about the frequency of p whose unrestricted first Type II hit falls there. In the frozen prefix, the exact conditional density is obtained from the corrected terminal width as in the linked involution proof.

## Sharper fixed-prefix bounds from the simultaneous Vieta classification

[Hardy's simultaneous complete collision classification](https://github.com/eliottcassidy2000/math/blob/4f1b7a0b1f10f56a889b238fda0afef2a331f3d4/research/erdos_straus_all_raw_divisor_collisions_vieta_classification_20261214.md) gives the sharper raw count \(\sim X^{1/3}\log X/(3m^{5/3})\). The distinct-cofactor proof above is independent and uses no orbit classification. Combining the orbit description with the fixed-prefix filters gives a different refinement:

**At most \(O_m(X^{1/3}/\log X)\) attainable rows through X have a noncanonical collision, and they contribute \(O_m(X^{1/3})\) eligible collision pairs.** For fixed m sufficiently large successful terminal rows have \(D=sq\) with \(s<m\) and q prime, or are Lucas-prime squares at m=5. The [two distinct square-lane residues](https://github.com/eliottcassidy2000/math/blob/a3c903a515c447b238c140a4cad0dea025517db7/research/erdos_straus_lucas_square_successive_prefix_incompatibility_20261214.md) are collision-free among eligible pairs; even counting all raw collisions at these sparse rows would cost \(X^{o(1)}\). Finite exceptional rows of fixed m cost a constant.

In Hardy's parametrization the first noncanonical state is \(Y=A m(n+1)(n+2)\), \(n=Am^2\), with \(\tau(A)\) raw pairs. Put \(Z=X^{1/3}\); this lane has \(A=O_m(Z)\). Its modulus is
\[
 D=n(n+1)(n+2)-1=f(Am^2+1),\qquad f(x)=x^3-x-1.
\]
For \(D=sq\), every prime \(\ell>m\) below q must avoid being a divisor of D. Ignoring finitely many primes of m and the discriminant, the number \(\nu(\ell)\) of forbidden residues of A is the number of roots of f modulo \(\ell\). The irreducible cubic's degree-one prime ideals are exactly those roots at good primes. By the prime-ideal form of Mertens (higher residue degrees have convergent inverse-norm sum), \(\sum_{\ell\le z}\nu(\ell)/\ell=\log\log z+O(1)\). The [standard upper-bound sieve](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12663) therefore saves a full logarithm. Ignore \(A\le Z^{1/2}\) at negligible cost, so q is beyond the sieve range. This proves \(O_m(Z/\log Z)\) first-state candidates, even without testing whether their common residue is eligible.

For weighted pairs expand \(\tau(A)\le2\sum_{d\mid A,\,d\le\sqrt{A}}1\) and impose \(A=db\) in the sieve. The interval for b has length \(O_m(Z/d)\) and we remove the primes dividing d from the sieve, paying \(\omega(d)=\prod_{\ell\mid d}(1-\nu(\ell)/\ell)^{-1}\), ignoring all \(\ell\le \max(m,3)\). Uniformly for \(d\le O_m(\sqrt Z)\) there is still a fixed-power sieve range and a full log saving. The harmonic sum \(\sum_{d\le O_m(\sqrt Z)}\omega(d)/d=O_m(\log Z)\): expand the product as squarefree convolution with coefficients \(O(1/\ell)\) at primes, whose reciprocal-weighted total Euler product converges. Summing the progression bounds proves \(O_m(Z)\) first-state pairs. All later negative states together have \(O_m(X^{1/5}\log^2 X)\) pairs by Hardy's growth bound and are negligible for both estimates. No prime-value conjecture is needed.

There is also a deterministic filter on every noncanonical negative state: a square seed parameter A never gives an attainable row. The coprime factors \(u,v\) in Hardy's \(Y²=Auv\) are then both squares. Since \(v-u=D\), the modulus factors as \((\sqrt v-\sqrt u)(\sqrt v+\sqrt u)\). Their gcd divides 2. As \(u<Y\) and \(v<D+Y\), the larger factor is at most \((\sqrt{m+1}+1)\sqrt Y<Y/2\) at every noncanonical row (use \(Y\ge m(m²+1)(m²+2)\)). Odd prime powers divide one factor, and the power of 2 in D, if any, is at most twice the larger factor because the two 2-adic valuations cannot both exceed one. Hence every prime power dividing D is less than Y and already in the prefix. More generally, for nonsquare A every odd prime \(\ell\mid D\) is a quadratic-residue prime for A, since \(\ell\nmid Yuv\), \(u\equiv v\bmod\ell\), and \(Y²=Auv\). These are necessary compatibility screens, not proofs of primality in any infinite lane.

## Replay

The replay verifies the exact canonical count for each row and counts the other collisions. For m=4 through 150000, it gives 400753 canonical and 10 noncanonical raw pairs (two at the cited Pell example). The latter need not all be compatible with a prefix.

```js
const cap=150000,spf=new Uint32Array(cap+1);
for(let p=2;p<=cap;p++)if(!spf[p])for(let y=p;y<=cap;y+=p)if(!spf[y])spf[y]=p;
function divs(y,k){let r=[1];while(y>1){const p=spf[y];let e=0;while(y%p===0){y/=p;e++;}
 const t=r;r=[];for(let j=0,a=1;j<=k*e;j++,a*=p)for(const b of t)r.push(a*b);}return r;}
function test(m,limit){
 let raw=0,can=0,non=0,nonExample=0;
 for(let y=1;y<=limit;y++){
   let D=m*y-1,R=new Map(),count=0,exception=0;
   for(const a of divs(y,2)){const p=a%D;if(R.has(p)){
     const b=R.get(p),lo=Math.min(a,b),hi=Math.max(a,b);
     if(hi===lo*(D+1))count++;else exception++;
   }R.set(p,a);}
   if(count!==(y%m===0?divs(y/m,1).length:0))throw Error("canonical count "+[m,y]);
   if(y===132840&&m===4){if(exception!==2)throw Error("Pell case");nonExample=exception;}
   raw+=count+exception;can+=count;non+=exception;
 }
 return [m,limit,raw,can,non,nonExample];
}
console.log(test(4,150000),test(5,35000),test(11,35000));
```
