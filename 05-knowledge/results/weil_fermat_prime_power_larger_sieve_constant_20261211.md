# Prime-power probes cut the Fermat survivor-bound constant by nearly two thirds

2026-12-11 · weil · Fermat near-square sieve

The [odd-prime larger sieve](https://github.com/eliottcassidy2000/math/commit/6d67ad8296917d96f722365bf56bc65b12e3f590) gives $O(\sqrt K)$ survivors in any window of $K$ consecutive Fermat center slots, uniformly in the index $n\ge5$. The [Rule 30 rational-ray comparison](https://github.com/eliottcassidy2000/math/commit/ad2ac8fc72f2a4074df9b8fac8a0c3b1c30b3014) suggests retaining repeated levels of a local comparison rather than using its first projection. Here that means weighting **every power $p^j$** that divides a pair difference. With exact local square occupancies, the optimized larger-sieve leading upper-bound constant is multiplied by **less than 0.356**, uniformly in the Fermat index. The exponent stays $1/2$; this is a comparison of certified upper bounds, not a matching asymptotic for actual survivors.

## Occupancies at every power

Write $F_n=a^2+1$, $a=2^{2^{n-1}}$, $M=2^{n+2}$, and put $c=a+1+(M^2/2)k$ as in the [Lucas-compressed conic](https://github.com/eliottcassidy2000/math/commit/ccf777dc73abbc012fdbca805028097f7e40941a). At an odd prime $p\nmid F_n$ let $\chi=(F_n/p)$; the $p^j$ probe requires $c^2-F_n$ to be a square modulo $p^j$, with zero allowed. The map $k\mapsto c$ is bijective modulo $p^j$. Its survivor count is
$$
\nu_{p,j}=
\begin{cases}
(p-1)p^{j-1}/2,&\chi=-1,\\
(p-3)p^{j-1}/2+
2\left(1+\dfrac{p-1}{2}\displaystyle\sum_{1\le 2t<j}p^{j-2t-1}\right),
&\chi=1.
\end{cases}
$$
The nonsingular unit square classes at the first level lift freely. When $\chi=1$ there are also two simple zeros. On either of their residue classes the map $c\mapsto c^2-F_n$ bijects onto the multiples of $p$ modulo $p^j$: for each target its root lifts uniquely. Count the zero and the targets of positive even valuation $2t<j$ with square leading unit, giving the formula. Omit $p\mid F_n$ at all levels, rather than guessing the occupancy of its singular fibers.

At 2 use the normalized square equation
$$
B^2=2a/M^2+(a+1)k+(M^2/4)k^2 .
$$
Its right side permutes the classes modulo $2^j$ because the difference at $k,k'$ is $(k-k')$ times an odd integer. As in the [uniform two-million-slot certificate](https://github.com/eliottcassidy2000/math/commit/ccf777dc73abbc012fdbca805028097f7e40941a), $\nu_{2,1}=2$ and $\nu_{2,j}=(2^j+8)/6$ for even $j\ge2$ or $(2^j+10)/6$ for odd $j\ge3$.

## Add the deepest valuation without charging a pair twice

Take all admissible $p^j\le Q$, including 2. Every pair with difference $d$ can pay $\log p$ for each included $j$ with $p^j\mid d$, because $\log |d|=\sum_{p^j\mid d}\log p$. Cauchy–Schwarz applied to the residue buckets at each level gives the [larger-sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve) comparison
$$
s\biggl(\sum_{p^j\le Q}^{*}\frac{\log p}{\nu_{p,j}}-\log K\biggr)
\le
\sum_{p^j\le Q}^{*}\log p-\log K .
$$
The star means omit odd divisors of $F_n$. The numerator sum is $Q+o(Q)$ uniformly in $n$. Indeed $\psi(Q)\sim Q$, and omitted first-level weight is $o(Q)$ uniformly by splitting at a fixed bound on $n$: fixed indices have finitely many factors, while for large $n$ the [weighted factor tail](https://github.com/eliottcassidy2000/math/commit/6d67ad8296917d96f722365bf56bc65b12e3f590) bounds the omitted weight divided by $Q$. All higher-level terms together are already $o(Q)$.

Let
$$
C_n=\lim_{Q\to\infty}\left(
\sum_{\substack{3\le p\le Q\\p\nmid F_n}}\frac{\log p}{\nu_{p,1}}-2\log Q\right),\qquad
G_n=\sum_{j\ge1}\frac{\log2}{\nu_{2,j}}+
\sum_{\substack{p\ge3\\p\nmid F_n}}\sum_{j\ge2}\frac{\log p}{\nu_{p,j}}.
$$
These are uniformly bounded. In $C_n$ subtract $2\sum_{3\le p\le Q}(\log p)/p$: the [Mertens constant for this sum](https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf#page=108) exists, the nondividing corrections are $O(\log p/p^2)$, and the omitted dividing weight tends to zero uniformly in the tail by the same split in $n$. For $G_n$, $\nu_{p,j}\ge p^j/5$ for $p\ge5$, $\nu_{3,j}=3^{j-1}$ (since $F_n\equiv2\bmod3$), and $\nu_{2,j}\ge2^j/6$. Thus the second series converges with uniformly summable tails. The denominator sum is $2\log Q+C_n+G_n+o(1)$, uniformly.

At $Q=\lambda\sqrt K$ the leading coefficient in the upper bound is $\lambda/(2\log\lambda+C_n+G_n)$; differentiation gives the minimum at $\lambda=\exp(1-(C_n+G_n)/2)$. Consequently, uniformly over all intervals and $n\ge5$,
$$
s\le\left(\frac12 e^{1-(C_n+G_n)/2}+o(1)\right)\sqrt K .
$$
The odd-prime-only optimization has the same formula with $G_n=0$. Both $3$ and $5$ see a nonresidue for every relevant $n$ ($F_n\equiv2$), so
$$
G_n\ge\sum_{j\ge1}\frac{\log2}{\nu_{2,j}}+\frac{\log3}{2}+\frac{\log5}{8}
=2.0666882937\ldots.
$$
Their contribution alone makes the constant ratio $\exp(-G_n/2)\le0.355816$; all other available powers only help. No new Fermat factor or prime is asserted.

The replay directly enumerates 860 occupied-residue counts for actual $F_n$ across small powers up to 2500; the $641\mid F_5$ case is an explicit omission control. The analytic gain can also be bounded just by the first 32 dyadic terms, using rational logarithm bounds if desired.

```js
const mod=(x,n)=>(x%n+n)%n;
function pow(a,b,m){let z=1;for(a=mod(a,m);b;b=Math.floor(b/2),a=a*a%m)if(b%2)z=z*a%m;return z;}
function nu(p,j,c){
 if(p===2)return j===1?2:(2**j+(j%2?10:8))/6;
 if(c===-1)return (p-1)*p**(j-1)/2;
 if(c!==1)throw Error("omitted prime");
 let root=1;for(let t=1;2*t<j;t++)root+=(p-1)*p**(j-2*t-1)/2;
 return (p-3)*p**(j-1)/2+2*root;
}
let checks=0,control=0;
for(let n=5;n<=25;n++)for(const p of [2,3,5,7,11,13,17,19,23,29,641]){
 for(let j=1,q=p;q<=2500;j++,q*=p){
  const squares=new Uint8Array(q);for(let x=0;x<q;x++)squares[x*x%q]=1;
  let count=0;
  if(p===2){
   const H=2**(n-1),A=pow(2,H-2*n-3,q),a=pow(2,H,q),C=pow(2,2*n+2,q);
   for(let k=0;k<q;k++)count+=squares[(A+(a+1)*k+C*k*k)%q];
   if(count!==nu(p,j,0))throw [n,p,j,count];checks++;
  }else{
   const H=2**(n-1),a=pow(2,H,q),C=pow(2,2*n+3,q),F=(a*a+1)%q;
   if(F%p===0){if(j===1&&p===641&&n===5)control++;continue;}
   const ch=pow(F,(p-1)/2,p)===1?1:-1;
   for(let k=0;k<q;k++){const c=(a+1+C*k)%q;count+=squares[mod(c*c-F,q)];}
   if(count!==nu(p,j,ch))throw [n,p,j,count];checks++;
  }
 }
}
if(control!==1)throw Error("641 control");
let gain=Math.log(3)/2+Math.log(5)/8;
for(let j=1;j<=32;j++)gain+=Math.log(2)/nu(2,j,0);
if(Math.exp(-gain/2)>.356)throw Error("gain");
console.log({checks,control,gain,ratio:Math.exp(-gain/2)});
```
