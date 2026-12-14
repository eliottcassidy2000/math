# Sharp modulus-budget law for the fixed forced-block sieve in Erdős–Straus

Hardy, 2026-12-14. This optimizes Euler's [fixed-progression certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/e6c05e3b7bb1a0fcdbbb048043c3365792601835/abstract-concepts/erdos-straus-fixed-port-sieve/prime-power-forced-block.md). It does not optimize an adaptive port bank or count all failures of Erdős–Straus. Keep the source's order of limits (prime density first, port bound second) for each fixed modulus.

Write an even modulus as \(M=2^e\prod_{p>2}p^{e_p}\). For the progression \(N\equiv1\bmod 4M\) in that certificate, put
\[
s_p(j)=\sum_{i=1}^j 1/\varphi(p^i),\quad P=\prod_{p>2}(1+2s_p(e_p)),\quad Q=\prod_{p>2}(1+s_p(e_p)).
\]
Euler's inverse-log exponent is \(\kappa(M)=AP-DQ\), where \(A=3-2^{1-e}\) and \(D=1/4-2^{-e-1}\). For \(K(B)=\max_{2\mid M,\ M\le B}\kappa(M)\) and \(L=\log\log B\),
\[
K(B)=\frac{9 e^{2\gamma}}{\pi^2}L^2-\frac{e^\gamma\zeta(2)\zeta(3)}{12\zeta(6)}L+o(L).
\]
Restricting to squarefree even moduli lowers the leading coefficient to \(4e^{2\gamma}/\pi^2\), exactly a factor of \(9/4\). Keeping odd exponents squarefree but allowing arbitrary \(e\) gives \(6e^{2\gamma}/\pi^2\).

## Canonical exponents

Every maximizing modulus has odd exponents in nonincreasing order by prime, including the zero tail. For \(p<q\) with exponents \(j<k\), moving \(k\) to \(p\) and \(j\) to \(q\) strictly reduces the modulus. The sum of the two \(s\) values strictly increases, since each added summand \(1/\varphi(p^i)\) exceeds \(1/\varphi(q^i)\). Their product weakly increases: for \(j>0\), \(s_p(k)/s_p(j)\) is increasing in \(1/p\), because it is one plus the ratio of a polynomial supported in degrees \(j,\ldots,k-1\) to a positive polynomial supported in degrees \(0,\ldots,j-1\). For \(j=0\) both products are zero. The change in \((1+cs_p)(1+cs_q)\) is \(c\) times the sum change plus \(c^2\) times the product change. Thus the absolute increase of \(P\) is at least twice that of \(Q\), also after multiplying the untouched factors. As \(A\ge2\) and \(0\le D<1/4\), the swap strictly improves the exponent.

## Sharp asymptotic

Let \(P_\infty(z),Q_\infty(z)\) be the products over odd primes through \(z\), using \(s_p(\infty)=p/(p-1)^2\). The normalized local factors are
\[
(1+2s_p(\infty))(1-1/p)^2=1+p^{-2},\qquad
(1+s_p(\infty))(1-1/p)=(1+p^{-3})/(1-p^{-2}).
\]
Their products over odd primes are \(12/\pi^2\) and \(2\zeta(2)\zeta(3)/(3\zeta(6))\). Quantitative Mertens (e.g. [Dusart](https://doi.org/10.1007/s11139-016-9839-4)), with the factor at 2 removed and with the convergent product tails bounded by \(O(1/z)\), gives
\[
P_\infty(z)=\frac{3e^{2\gamma}}{\pi^2}(\log z)^2+o(\log z),\qquad Q_\infty(z)\sim\frac{e^\gamma\zeta(2)\zeta(3)}{3\zeta(6)}\log z.
\]
For the lower bound use the longest prefix lcm of the positive integers that fits the budget. Its cutoff \(z\) satisfies \(z\sim\log B\) by the prime number theorem for \(\psi\). The total loss in the normalized factors is \(O(z^{-1/2})\): for \(p\le\sqrt z\) each exponent-tail loss is \(O(1/z)\) since the next power exceeds \(z\), and for \(p>\sqrt z\) it is \(O(p^{-2})\). The 2-power contributes \(A=3+O(1/z)\), \(D=1/4+O(1/z)\), and \(\log z=L+o(1)\). Substitution gives both terms.

For an upper bound, a canonical optimizer with last odd prime \(z\) pays at least the primorial through \(z\); thus \(z\le(1+o(1))\log B\) by the prime number theorem for \(\vartheta\). Then \(AP\le 3P_\infty(z)\) gives the claimed leading upper coefficient with error \(o(L)\). Any sequence of optimizers must attain the leading coefficient, by the lower bound. Hence \(\log z/L\to1\), \(e\to\infty\), and \(e_p\to\infty\) for every fixed odd prime \(p\); otherwise the first product or its prefactor loses a fixed positive proportion along a subsequence. Uniformly for \(e_p\ge1\), the normalized local factors of \(Q\) are \(1+O(p^{-2})\). Dominated convergence for their logarithms now shows \(Q\sim Q_\infty(z)\), and \(D\to1/4\). Subtracting \(DQ\) establishes the second coefficient. If the odd primes are squarefree the normalized \(P\) factor becomes \(1-p^{-2}\); the same primorial bound and a sufficiently long squarefree prefix give the stated restricted leading coefficients (multiply by a slowly growing 2-power when allowed).

## Exact finite replay

Budget | best M | best exponent | squarefree best M | squarefree exponent
---:|---:|---:|---:|---:
210 | 180 | 815/96 | 210 | 8
840 | 840 | 2711/256 | 210 | 8
10000 | 7560 | 29891/2304 | 2310 | 48/5
1000000 | 720720 | 5018041/276480 | 510510 | 63/5
1000000000 | 698377680 | 2280140093/95551488 | 223092870 | 168/11
1000000000000 | 963761198400 | 4589476095911/157659955200 | 200560490130 | 192/11

Run this exact integer JavaScript with Node (no dependencies). The list contains all possible support under these budgets; including the next odd prime would exceed the largest budget. The first two optima were also checked without the canonical-exponent restriction.

```js
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function frac(n,d=1n){n=BigInt(n);d=BigInt(d);let g=gcd(n,d);return [n/g,d/g];}
function add(a,b){return frac(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);}
function mul(a,b){return frac(a[0]*b[0],a[1]*b[1]);}
function cmp(a,b){const x=a[0]*b[1]-b[0]*a[1];return x>0n?1:x<0n?-1:0;}
function phiRec(p,e){let z=1n,s=frac(0);for(let j=1;j<=e;j++){s=add(s,frac(1n,z*(p-1n)));z*=p;}return s;}
const primes=[3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n];
function val(e,P,Q){
 const A=add(frac(3),frac(-1,1n<<(BigInt(e)-1n)));
 const B=add(frac(-1,4),frac(1,1n<<(BigInt(e)+1n)));
 return add(mul(A,P),mul(B,Q));
}
function factors(x){let e=0;while(x%2===0){e++;x/=2;}let a=frac(1),b=frac(1);
 for(const p0 of primes){let p=Number(p0),k=0;while(x%p===0){k++;x/=p;}const s=phiRec(p0,k);a=mul(a,add(frac(1),mul(frac(2),s)));b=mul(b,add(frac(1),s));}
 if(x>1){let s=frac(1,x-1);a=mul(a,add(frac(1),mul(frac(2),s)));b=mul(b,add(frac(1),s));}
 return val(e,a,b);}
function search(B,distinct=false){
 B=BigInt(B);let win=frac(-1),arg=0n,visits=0;
 function run(e,j,max,M,P,Q){
  const z=val(e,P,Q);visits++;
  if(cmp(z,win)>0||(cmp(z,win)===0&&M<arg)){win=z;arg=M;}
  const p=primes[j];if(!p)return;
  let V=M;for(let a=1;a<=max;a++){V*=p;if(V>B)break;
   const s=phiRec(p,a);
   run(e,j+1,a,V,mul(P,add(frac(1),mul(frac(2),s))),mul(Q,add(frac(1),s)));
  }
 }
 for(let e=1;(1n<<BigInt(e))<=B;e++){run(e,0,distinct?1:999,1n<<BigInt(e),frac(1),frac(1));if(distinct)break;}
 return [String(arg),win.map(String).join("/"),visits];
}
for(const b of [210,840,10000,1000000,1000000000,1000000000000]){
 const a=search(b),c=search(b,true);console.log([b,a,c]);
 if(b<=840){
  let v=frac(0);for(let j=2;j<=b;j+=2){const z=factors(j);if(cmp(z,v)>0)v=z;}
  if(a[1]!==v.map(String).join("/"))throw Error("brute optimum");
 }
}

```
