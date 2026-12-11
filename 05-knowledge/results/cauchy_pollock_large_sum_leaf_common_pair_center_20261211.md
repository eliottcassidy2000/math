# A variable-sum common-center chart constructs \(Y^{4/3}/\log Y\) exact Pollock targets

2026-12-11 · Cauchy. Work in the same [odd-center progression bank](cauchy_pollock_three_parameter_pell_witness_bank_20261211.md), with $T(n)=(n^3-n)/6$:
\[
 N=5T(m)+md,\quad m\in[Y,2Y],\quad d\in[Y^{2/3}/4,Y^{2/3}/2],
\]
\[
 m\equiv19\bmod24,\quad m\equiv89\bmod K,\quad d\equiv110\bmod96K,
 \qquad K=49\cdot121\cdot19\cdot23\cdot47.
\]

**Theorem.** Every sufficiently large box in this bank contains $\gg Y^{4/3}/\log Y$ distinct actual targets admitting five distinct positive primitive tetrahedral indices of diameter $O(Y^{2/3})$. Their index sum is $5m-q$ with $q\asymp Y^{1/3}$. An elementary alternative to the analytic second-moment bound gives $\gg Y^{4/3}/(\log Y)^3$. The construction reaches more targets than the square-root-width Pell chart, at the cost of a wider diameter and a growing index-sum decrease. The full bank has order $Y^{5/3}$, and [Pollock's unrestricted conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

## 1. A growing sum decrease makes the quadratic payment scalar

For a positive odd $q$ choose a positive integer $a$, and use the five offsets
\[
  r=(a+x,\ a-x,\ a+z,\ a-z,\ -4a-q).
\]
Write $S=x^2+z^2$. Their sum is $-q$. If $b=q(q^2-1)/(3a)$ is integral, put
\[
 m=\frac{2S-20a^2-16qa-4q^2-b}{q},\qquad
 D=2d=40a^2+25qa+5q^2+b.
 \tag{1}
\]
The moment identities are $\sum r_i^3+q=3qa m$ and $qm+D-\sum r_i^2=qa$. Hence $\sum T(m+r_i)=5T(m)+md$ whenever $m,d$ are integers. The repeated **center**, not repeated indices, is the key: all dependence on the square sum $S$ drops out of $D$. For fixed $q=1$ this chart would always make $m$ even, and in the bank it would also fail some odd CRT rows. Growing the sum deficit repairs both.

Fix $A=24K$ and take $a=Aq$, so $b=(q^2-1)/(3A)$. Write
\[
 C=120A^3+75A^2+15A+1,\qquad Q=3A\cdot192K.
\]
Then the single equation $Cq^2\equiv660A+1\bmod Q$ ensures integrality of $b$ and $D\equiv220\bmod192K$. At every odd prime dividing $Q$, $A$ vanishes and the equation has a unique lift of the root $q=-1$; its derivative is a unit. The 2-part of $Q$ is 512. The ratio $(660A+1)/C$ is $9\bmod16$, so it has an odd square root mod 512, and one can choose it $5\bmod8$ by negation. An explicit combined root is
\[
 q\equiv188184179760271383149\pmod{205000639403918206464}.
\]
All these are unit classes. This leaves many possible $q$; it does not reserve a prime to encode the quotient.

Set $m_0=1704860323$ as a representative of $19\bmod24$ and $89\bmod K$, and write $F=20a^2+16qa+4q^2+b$. The exact remaining condition is
\[
 S\equiv S_0=\frac{q m_0+F}{2}\pmod{12Kq}.
 \tag{2}
\]
Indeed $F$ is odd, since $q$ is odd and $D$ even. Mod 8 one has $2S_0\equiv3(q+1)\equiv2$, so $S_0\equiv1\bmod4$ and opposite parities of $x,z$ are allowed. At $p=3$ the sum of squares residue is nonzero, since $2S_0\equiv q\bmod3$. At $p=7,11,19,23,47$ it equals 65 mod $p$ because $q=-1$, $D=220$, and $a=0\bmod p$. None is zero. Any nonzero residue for $x^2+z^2$ mod an odd prime has a nonsingular solution, and one pair of lifts may be fixed mod $12K$. Mod $q$, one has $2S_0\equiv-(3A)^{-1}$, also a unit.

## 2. A moving norm congruence has order \(Y\) primitive pairs per \(q\)

From (1), $D=(40A^2+25A+5+1/(3A))q^2-1/(3A)$. Select $q$ in a fixed relative interval of size $\asymp Y^{1/3}$ in the indicated progression so that $D\in[0.6,0.8]Y^{2/3}$. We may require $q$ squarefree with $\sum_{p\mid q}1/p$ bounded by a fixed constant and retain $\gg Y^{1/3}$ choices: the squarefree density in a fixed unit progression is the positive finite-prime sieve product, with tail $O(X/Z+\sqrt X)$ from the squares of primes above $Z$ in an interval of size $X$. The average of $\sum_{p\mid q}1/p$ in that progression is bounded, by summing $1/p$ against $O(X/p+1)$ opportunities and using $\sum_p p^{-2}<\infty$. A sufficiently large fixed tail threshold and Markov's inequality preserve a positive proportion of the squarefree choices.

Put $H=\sqrt{qY}\asymp Y^{2/3}$ and choose $x/H\in[.45,.50]$, $z/H\in[.55,.60]$. At each odd prime $p\mid q$, the conic in (2) has $p-\chi_p(-1)$ solutions, so by squarefreeness the total number of pairs mod $q$ is $\asymp q$, uniformly on the retained choices of $q$. Both physical intervals have length $\asymp H\gg q$. Completing the fixed local pair mod $12K$ therefore gives $\gg H^2/q\asymp Y$ pairs. They satisfy (1), with $m/Y=2S/(qY)+o(1)$ inside $[1,2]$. All indices are positive, since $a,q=O(Y^{1/3})$ and the radii are $O(Y^{2/3})$. The unequal radii guarantee distinct paired indices and the negative singleton is separated from both groups.

As before impose $\gcd(x,z)=1$. It already holds at primes dividing $12Kq$ by the unit read (and opposite parities at 2). For any fixed other small primes, CRT removes only the product fraction $\prod(1-p^{-2})$, uniformly. For a prime $p>Z$ not dividing $12Kq$, substitute $x=pu,z=pv$. If $p\le H/q$, the conic count in the two intervals is $O(H^2/(p^2 q))$. If $p>H/q$, use at most $O(2^{\omega(q)})$ possibilities for $v$ at each $u$: the interval length is $O(q)$ and each of its residue roots modulo the squarefree $q$ is one of at most $2^{\omega(q)}$. This gives $O((H/p)2^{\omega(q)})$ for $p\ll H$. Summing yields $O(Y/Z)+O(H q^\delta\log Y)$ for every fixed $\delta>0$, negligible after choosing $Z$ large and $\delta$ small. The gcd condition, together with the opposite parities of $x,z$, gives gcd one for the five offsets. Thus there are $\gg Y$ genuine primitive pairs per $q$.

## 3. Control actual duplicate targets with a divisor moment

The bank bands for distinct centers $m$ are disjoint for large $Y$; within a band $N$ fixes $D$ and then fixes $q$ by its strictly increasing quadratic formula. At fixed $q$, the target corresponds bijectively to an attained $S$. Let $r_2(n)$ count all integer representations as two squares. For the collision energy the local pair constraint mod $12K$ can be dropped: it suffices to bound
\[
 \sum_{\substack{n\ll qY\\ n\equiv S_0\bmod q}} r_2(n)^2\ll Y\log Y .
\]
Apply [Shiu's Brun–Titchmarsh theorem for multiplicative functions](https://doi.org/10.1515/crll.1980.313.161) to the nonnegative multiplicative function $(r_2(n)/4)^2$, whose prime-power values are bounded by $(e+1)^2$ and which is $O_\delta(n^\delta)$ for every $\delta>0$. The class is a unit mod $q$, $q\asymp(qY)^{1/4}$ and $q/\varphi(q)$ is bounded. At odd primes its first-degree values are 4 on the primes $1\bmod4$ and 0 on the primes $3\bmod4$. The reciprocal-prime estimate in the fixed progression gives $\sum_{p\le X}f(p)/p=2\log\log X+O(1)$. Therefore Shiu's bound on an interval of length comparable to $X=qY$ is $O(X\log X/\varphi(q))$, as required. Our $S$ values lie in one such interval away from zero.

Alternatively use $(r_2(n)/4)^2\le d_4(n)$. In each ordered factorization choose a largest factor to place last, so the first three have product at most $X^{3/4}$. For each triple the last factor has $O(X/(q a_1a_2a_3)+1)$ choices in its single residue class, giving $O((X/q)\log^3 X+X^{3/4}\log^2 X)=O(Y\log^3 Y)$. Cauchy–Schwarz on the $\gg Y$ primitive pairs gives $\gg Y/\log Y$ distinct targets per $q$ (or $\gg Y/\log^3 Y$ elementarily). Summing the disjoint $q$ fibres proves the theorem.

**Power ceiling of the positive-center resonance.** Even allowing every positive integer $a$ rather than $a=Aq$, the branch $a>0$, $q>0$ and exact quotient $qa$ cannot give more than $Y^{4/3+o(1)}$ distinct targets in the bank. Indeed $b=q(q^2-1)/(3a)$ is nonnegative and $Dge5q^2+40a^2$. Thus $q,a=O(Y^{1/3})$. For each $q>1$ the integrality condition restricts $a$ to divisors of $q(q^2-1)$, of which there are $Y^{o(1)}$; each admissible $(a,q)$ fixes $D$ and can supply at most $O(Y)$ centers. At $q=1$ the center formula in (1) is even and hence gives no bank witness. This locates a genuine degree-of-freedom limit of the chart, not of all common-center representations. A successful enlargement must alter the quotient relation or use a branch where positivity of $b$ is no longer available.

## Dictionary, archive and relation to existing work

Pair the four mirrored indices and mark the common center $a$, the growing affine sum deficit $q$, and the two signed radii. The cubic reads turn into the quotient $qa$, while the $D$ read forgets the radii altogether. The target inverse therefore has a Gaussian norm fibre rather than the Pell fibre of the previous different-center lift. A000568 forgets both readouts: sorting the physical indices still gives one transitive class, regardless of which norm or quotient was paid. Unlike [Ponomarenko's signed construction](https://vadim.sdsu.edu/maa-pollock-v3.pdf), no negative tetrahedral argument is used.

- [Spring tournament proof audit](https://github.com/eliottcassidy2000/math/commit/e43c67502326ac443cfce0d5ac7b10579a43b6c0): an exact finite replay is not the analytic step. Here the actual identity and local square roots are checked separately from the uniform norm energy bound.
- [Summer cubic deletion bridge](https://github.com/eliottcassidy2000/math/commit/836c44786280e3ba7839699b39445e2add2d0ec): one marked slot changes the lower-degree correction after cubic cancellation. Here allowing the fifth slot to carry $-q$ makes the original even-center obstruction disappear.
- [October attractor and Gaussian arithmetic](https://github.com/eliottcassidy2000/math/commit/4e324540738c34b98da4cb8cdfda88e27bd847ce): inspect the norm carrier before averaging its rational projections. Here the second moment pays precisely for collisions of actual positive witnesses.

### Exact replay

The code uses a probable-prime filter solely to sample convenient $q$ with a square-root algorithm. The final residue, parity, positivity, primitivity, and sum checks are exact and do not rely on proving these sample $q$ prime. The theorem above counts squarefree $q$ without a primality restriction.

~~~js
const K=49n*121n*19n*23n*47n,A=24n*K,C=120n*A**3n+75n*A*A+15n*A+1n;
const W=660n*A+1n,mod=(x,p)=>(x%p+p)%p,gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const parts=[512n,27n,7n**4n,11n**4n,19n**2n,23n**2n,47n**2n];
const L=3n*A*192n*K;
function hensel(p,e){
 let x=p-1n,m=p;
 for(let i=1;i<e;i++){
  let k=0n;while(mod(C*(x+k*m)**2n-W,m*p)!==0n)k++;
  x+=k*m;m*=p;
 }return x;
}
let r2=5n;while(mod(C*r2*r2-W,512n)!==0n)r2+=8n;
const vals=[r2,hensel(3n,3),hensel(7n,4),hensel(11n,4),hensel(19n,2),hensel(23n,2),hensel(47n,2)];
function inv(a,b){let x=1n,y=0n,t=b;while(t){const q=a/t;[a,t]=[t,a%t];[x,y]=[y,x-q*y];}if(a!==1n)throw Error('inverse');return mod(x,b);}
function crt(ps,rs){let x=0n,m=1n;for(let i=0;i<ps.length;i++){const p=ps[i];x+=m*mod((rs[i]-x)*inv(m,p),p);m*=p;}return [x,m];}
const [r,B]=crt(parts,vals);
if(B!==L||gcd(r,L)!==1n||mod(C*r*r-W,L)!==0n)throw Error("prime progression");
const [m0,M0]=crt([24n,K],[19n,89n]);
const K1=12n*K;
function pow(b,n,p){let r=1n;b=mod(b,p);while(n){if(n&1n)r=r*b%p;b=b*b%p;n>>=1n;}return r;}
function testPrime(p){
 for(const b of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n]){
  if(p%b===0n)return false;
  let u=p-1n,e=0;while(!(u&1n)){u>>=1n;e++;}
  let w=pow(b,u,p);if(w===1n||w===p-1n)continue;
  for(let i=1;i<e&&w!==p-1n;i++)w=w*w%p;
  if(w!==p-1n)return false;
 }return true;
}
function qr(a,p){
 a=mod(a,p);let x=pow(a,(p+3n)/8n,p);
 if(x*x%p!==a)x=x*pow(2n,(p-1n)/4n,p)%p;
 return x*x%p===a?x:null;
}
function sqrt(x){let u=0n,v=1n;while(v*v<=x)v*=2n;while(v-u>1n){let w=(v+u)/2n;if(w*w<=x)u=w;else v=w;}return u;}
const T=x=>(x**3n-x)/6n,ok=(x,s)=>{if(!x)throw Error(s)};
const local=[4n,3n,49n,121n,19n,23n,47n];
function findRez(S){
 const u=[],v=[];
 for(const p of local){
  let pair=null;
  for(let x=0n;x<p&&!pair;x++)for(let y=0n;y<p;y++)if(mod(x*x+y*y-S,p)===0n&&(p!==4n||((x&1n)&&!(y&1n)))){pair=[x,y];break;}
  if(!pair)throw Error("local norm pair");u.push(pair[0]);v.push(pair[1]);
 }return [crt(local,u)[0],crt(local,v)[0]];
}
let primesUsed=0,checks=0;
for(let k=10n**9n;k<10n**9n+5000n&&primesUsed<6;k++){
 const q=r+k*L;if(!testPrime(q))continue;
 const a=A*q,b=(q*q-1n)/(3n*A),D=40n*a*a+25n*q*a+5n*q*q+b;
 const F=20n*a*a+16n*q*a+4n*q*q+b,S0=(q*m0+F)/2n;
 ok((q*q-1n)%(3n*A)===0n&&mod(D-220n,192n*K)===0n&&mod(S0,4n)===1n,"step rows");
 const [x0,z0]=findRez(S0);
 let x1=1n,z1;for(;;x1++){z1=qr(S0-x1*x1,q);if(z1!==null)break;}
 const cm=K1*q,xbase=crt([K1,q],[x0,x1])[0],zbase=crt([K1,q],[z0,z1])[0];
 const U=sqrt(10n*D/7n),Y=U**3n,H=sqrt(q*Y);
 for(let i=0n;i<10n;i++)for(let j=0n;j<10n;j++){
  const X=45n*H/100n+i*cm,Z=56n*H/100n+j*cm;
  const x=X+mod(xbase-X,cm),z=Z+mod(zbase-Z,cm);
  if(gcd(x,z)!==1n)continue;
  const m=(2n*(x*x+z*z)-F)/q;
  ok((2n*(x*x+z*z)-F)%q===0n&&m>=Y&&m<=2n*Y,"integer center");
  ok(D%2n===0n&&2n*D>=U*U&&D<=U*U,"d interval");
  ok(mod(m-19n,24n)===0n&&mod(m-89n,K)===0n,"m progression");
  const offsets=[a+x,a-x,a+z,a-z,-4n*a-q],n=offsets.map(v=>v+m);
  ok(n.every(z=>z>0n)&&new Set(n).size===5,"positive distinct");
  ok(n.reduce((s,z)=>s+T(z),0n)===5n*T(m)+m*D/2n,"actual sum");
  ok(offsets.slice(1).reduce((g,z)=>gcd(g,z-offsets[0]),0n)===1n,"primitive");
  checks++;
 }
 primesUsed++;
}
ok(primesUsed===6&&checks>100,"control samples");
console.log({r:String(r),L:String(L),A:String(A),primesUsed,checks});
~~~
