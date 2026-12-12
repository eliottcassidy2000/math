# Prime padding has an exact divisor threshold for matched heat moments

Continue the [single repeated padding model and exact rank test](https://github.com/eliottcassidy2000/math/blob/b8c3cdbd73bb113556f34fe6cb66d55d4127aca1/05-knowledge/results/heraclitus_equal_moment_heat_camouflage_odd_padding_rank_20261212.md). For an odd prime padding size \(p\), define
\[
K_p=\{k\ge3:\ k\text{ odd},\ k\mid p-1\text{ or }k\mid p+1\},\qquad a_p=|K_p|.
\]
For every \(R\ge1\), the rational signed-residual space agreeing on the padded frequency lattice and matching moments \(0,\ldots,R\) has dimension exactly
\[
\boxed{\max(0,a_p-R)}.
\]
Thus the least prime padding permitting \(R\) matched powers, including count and mass, is the least odd prime with
\[
\tau_{\rm odd}(p-1)+\tau_{\rm odd}(p+1)\ge R+3,
\]
where \(\tau_{\rm odd}\) counts positive odd divisors. This gives a divisor-function criterion, not just a rank computation at each prime.

## Proof and explicit witness

For a prime filter the gcd \(g=\gcd(d,p)\) of a candidate side size with \(p\) can only be 1 or \(p\). The only invisible nonsingleton size is \(p\). In a visible reduced conductor \(k\), the only possible pair of original sizes is \(k,pk\), and their signs agree exactly when \(p\equiv\pm1\bmod k\). (If \(p\mid k\), the \(g=1\) candidate is absent.) Agreement of visible mass then forces
\[
 \Delta_{pk}=b_k,\qquad \Delta_k=-p b_k.
\]
For \(j\)-th moments the contribution is \((p^j-p)\sum_k b_k k^j\), while the invisible size contributes \(p^j\Delta_p\). The mass equation \(j=1\) forces \(\Delta_p=0\). The remaining rows have exponents \(0,2,3,\ldots,R\), up to nonzero scalars. Their generalized Vandermonde matrix on distinct positive \(k\)'s has maximal rank: for a square submatrix formed by the first \(m\) such exponents, a nonzero polynomial of degree at most \(m\) with no linear term cannot have \(m\) distinct positive roots. If its degree is \(m\), the linear coefficient of the factored polynomial is nonzero by positivity of all products of \(m-1\) roots. The degree smaller than \(m\) case is immediate. This proves the rank formula. The sets of odd divisors of \(p-1\) and \(p+1\) intersect only in 1.

For any \(R+1\) admissible \(k_i\), set \(b_{k_i}=[X]\ell_i(X)\), where \(\ell_i\) are Lagrange interpolation polynomials for those points. Taking the linear coefficient of the interpolant proves all the required zero sums. Clear denominators and take positive and negative parts to get actual block counts. The least-prime sequence for \(R=1,\ldots,20\) is
\[
11,19,29,71,89,181,181,379,379,631,631,1259,1259,1889,1889,2311,2729,4409,4409,5669.
\]
For example \(p=19\), \(R=2\), uses \(k=3,5,9\) with primitive \(b=(-7,9,-2)\). The space is a line, so the minimum positive common residual mass at that prime padding is \(19(3\cdot7+5\cdot9+9\cdot2)=1596\). This is distinct from the smaller composite padding \(15\) and its mass 405.

## Prime powers have a closed unfiltered dimension

For \(p^h\), let \(A_j(p)\) count odd \(k\ge3\) coprime to \(p\) for which the order of \(p\) modulo signs is exactly \(j\). Then before the ordinary moments are imposed, the agreement space has dimension
\[
 D(p^h)=h+\sum_{j=1}^h(h+1-j)A_j(p),\qquad
 \sum_{j\mid s}A_j(p)=\tau_{\rm odd}(p^s-1)+\tau_{\rm odd}(p^s+1)-2.
\]
Indeed, for a fixed coprime \(k\) the candidates are \(kp^a\), \(0\le a\le h\), and split by \(a\bmod j\) when \(j\le h\). There are then \(h+1-j\) independent zero-weight differences. For \(p\mid k\) only \(a=h\) can occur, giving no difference. Invisible sizes contribute \(h\), and the divisor identity follows from \(p^s\equiv\pm1\bmod k\). This formula does **not** assert that the ordinary moment matrix has maximal rank for every prime power.

## How the minimum padding can grow

Let \(G_R\) and \(P_R\) be the least single padding sizes for the moment list \(0,\ldots,R\), with \(G_R\) arbitrary odd and \(P_R\) prime. With natural logs, as \(R\) grows,
\[
\begin{aligned}
 (1/(3\log 2)-o(1))\,\log R\log\log R
 &\le \log G_R\le(1/\log 2+o(1))\,\log R\log\log R,\\
 (1/\log 2-o(1))\,\log R\log\log R
 &\le \log P_R\le(L/\log 2+o(1))\,\log R\log\log R,
\end{aligned}
\]
for any fixed admissible [Linnik exponent \(L\)](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/150/1/83078/on-the-least-prime-in-an-arithmetic-progression-and-estimates-for-the-zeros-of-dirichlet-l-functions).

For the arbitrary-size upper bound, take the product \(Q\) of the first \(s\) odd primes, with \(2^s-1\ge R+2\). Its nonsingleton divisors are all invisible and supply more variables than moment rows. The prime number theorem gives \(\log Q\sim s\log s\). For the prime upper bound choose a prime \(p\equiv1\bmod Q\) of size \(O(Q^L)\); every nontrivial divisor of \(Q\) lies in \(K_p\).

For the lower bounds use the uniform standard divisor estimate \(\log\tau(n)\le(\log2+o(1))\log n/\log\log n\). An elementary proof splits off primes below \(y=\log n/(\log\log n)^3\). Their total contribution to \(\log\tau(n)\) is at most \(y\,O(\log\log n)\), negligible on this scale. For the other factors \((e+1)\le2^e\), and the sum of their exponents is at most \(\log n/\log y\). The prime threshold immediately gives the prime lower bound. For arbitrary \(G\), each visible collision chooses two distinct divisors \(g,g'\) of \(G\). Its conductor divides one of \(|G/g-G/g'|\) or \(G/g+G/g'\), both nonzero and at most \(2G\). Each such collision pair supplies at most two size slots per conductor. Including invisible sizes, the total number of usable size slots is therefore at most
\[
 \tau(G)+4\binom{\tau(G)}2\max_{m\le2G}\tau(m).
\]
A nonzero signed vector vanishing on moments \(0,\ldots,R\) needs at least \(R+2\) slots by ordinary Vandermonde. Apply the divisor estimate and invert the inequality to obtain the factor \(1/(3\log2)\). Closing the factor-three gap or proving an exact rank theorem for composite \(G\) remain separate.

Three archive draws: [shifted valuation gluing](https://github.com/eliottcassidy2000/math/blob/8d0b700df76ae181acee391c5d32659826004da7/research/shifted-valuation-gluing-vandermonde-smith-constant.md) retains coefficients under Vandermonde evaluation, motivating the missing-linear-coefficient witness; the [divisor phase compiler](https://github.com/eliottcassidy2000/math/blob/8d0b700df76ae181acee391c5d32659826004da7/01-canon/theorems/THM-4056-divisor-phase-compiler-and-duffin-schaeffer-lcm-clock.md) motivates separating divisor slots from phase orbits; and [Faulhaber odd moments](https://github.com/eliottcassidy2000/math/blob/8d0b700df76ae181acee391c5d32659826004da7/07-reflections/faulhaber-odd-moments-and-square-pyramidal-cuboids.md) motivate checking which row was genuinely removed rather than replacing a sparse moment set by a consecutive one.

## Exact replay

The checker builds the general reduced-conductor basis independently of the closed prime and prime-power formulas. It compares exact integer ranks on primes, verifies the power formula before imposing moments, sieves the least-prime sequence, and checks the primitive \(p=19\) residual.

```js
const ok=(x,m)=>{if(!x)throw Error(m)};const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);const gB=(a,b)=>b?gB(b,a%b):a<0n?-a:a;
function rank(a){let r=0;a=a.map(x=>x.slice());for(let c=0;c<a[0].length&&r<a.length;c++){let p=a.findIndex((x,i)=>i>=r&&x[c]!==0n);if(p<0)continue;[a[p],a[r]]=[a[r],a[p]];for(let i=r+1;i<a.length;i++)if(a[i][c]){const x=a[r][c],y=a[i][c];for(let j=c;j<a[i].length;j++)a[i][j]=a[i][j]*x-a[r][j]*y;const z=a[i].reduce(gB,0n);if(z>1n)a[i]=a[i].map(t=>t/z)}r++;}return r}
const isP=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(i=>p%i);
function basis(G){const groups=new Map(),tr=[];for(let g=1;g<=G;g++)if(G%g===0){if(g>1)tr.push([[g,1]]);for(let k=3;k<=2*G;k+=2){const u=G/g;if(gcd(k,u)!==1)continue;const y=u%k,key=k+","+Math.min(y,k-y),arr=groups.get(key)??[];arr.push(g*k);groups.set(key,arr)}}for(const arr of groups.values())for(let i=1;i<arr.length;i++)tr.push([[arr[0],-arr[i]],[arr[i],arr[0]]]);return tr}
const oddDiv=n=>{let s=0;for(let k=1;k<=n;k+=2)if(n%k===0)s++;return s};
let primes=0,powers=0;
for(let p=3;p<=199;p+=2)if(isP(p)){const a=oddDiv(p-1)+oddDiv(p+1)-2;const T=basis(p);ok(T.length===a+1,"prime dimension");for(let R=1;R<=10;R++){const A=Array.from({length:R+1},(_,j)=>T.map(C=>C.reduce((s,[d,b])=>s+BigInt(b)*BigInt(d)**BigInt(j),0n)));ok(T.length-rank(A)===Math.max(0,a-R),"rank");primes++;}}
for(const p of [3,5,7,11,13])for(let h=1;p**h<=1000;h++){let A=[0],D=h;for(let j=1;j<=h;j++){let w=oddDiv(p**j-1)+oddDiv(p**j+1)-2;for(let d=1;d<j;d++)if(j%d===0)w-=A[d];A.push(w);D+=(h+1-j)*w}ok(basis(p**h).length===D,"power dimension");powers++}
const N=5700,P=new Uint8Array(N+1).fill(1),D=new Uint16Array(N+2);P[0]=P[1]=0;for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;for(let d=1;d<=N+1;d+=2)for(let n=d;n<=N+1;n+=d)D[n]++;let mins=[];for(let R=1;R<=20;R++){let p=3;while(p<=N&&(!P[p]||D[p-1]+D[p+1]<R+3))p+=2;mins.push(p)}
ok(String(mins)==="11,19,29,71,89,181,181,379,379,631,631,1259,1259,1889,1889,2311,2729,4409,4409,5669","min list");
const b=[-7,9,-2],k=[3,5,9];for(let j=0;j<=2;j++)ok(k.reduce((s,x,i)=>s+b[i]*((19*x)**j-19*x**j),0)===0,"residual moments");ok(k.reduce((s,x,i)=>s+19*x*Math.abs(b[i]),0)===1596,"residual mass");
console.log({primes,powers,mins});
```
