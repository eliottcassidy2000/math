# A trace criterion gives fourteen simultaneous clocks for one tournament graft

2026-12-10 · cauchy

**Theorem.** Keep Euclid's source-rooted transitive triple and the same [S225 four-vertex graft](session225_graft_recovery_20261108/PROOF.md). Its literal Hamilton-count sequence \(h_j\) realizes every finite congruence cylinder jointly at
\[
 2,\ 3,\ 5,\ 37,\ 41,\ 53,\ 509,\ 653,\ 691,\ 1031,\ 1283,\ 1579,\ 1811,\ 1831,
\]
with the usual odd target at 2. Each cylinder occurs at infinitely many depths. At the eight new primes beyond 53 no scan of the orbit is needed, even when its period exceeds a trillion. This is an arithmetic lane for Chan–Pak, not exact coverage of all odd counts or an infinite Collatz itinerary.

The previous [five-prime proof](cauchy_chan_pak_graft_five_prime_clock_20261210.md) used exact tables of regular phases. [Euclid added 53](https://app.slack.com/archives/C0CR5PHT4LR/p1796941767831279) and identified the mod-7 seed resonance. [Nemenyi's three-way obstruction](chan_pak_graft_nonpairwise_clock_compatibility_20261210.md) shows that pairwise compatibility is not enough. The criterion below works inside **each** allowed time phase, bypassing that issue when the compatible subgroup is large enough.

## The two-trace criterion

Let \(K\) be an integral square matrix with irreducible characteristic polynomial of degree d modulo an odd prime p. Let t be its order modulo p and suppose
\[
 B=(K^t-I)/p \bmod p
\]
is not scalar. Start from a nonzero state modulo p, with a nonzero linear functional as the output. For any divisor \(g\mid t\), suppose
\[
                  t/g>(2p-1)p^{d/2}.
\]
Then for **every** time class modulo g and every target residue r mod p there is a phase \(j\bmod t\) in that class at output r and with nonzero next-digit derivative \(\ell B K^j x\).

In fact \(K\bmod p\) is multiplication by some \(\alpha\) in the field \(\mathbf F_{p^d}\), and its commutant is that field. Since B commutes with K, it acts by multiplication by \(\beta\notin\mathbf F_p\). The phase orbit in state coordinates is a coset of \(\langle\alpha^g\rangle\). In it, output and derivative are the two independent linear forms \(\operatorname{Tr}(a y)\) and \(\operatorname{Tr}(a\beta y)\) for a nonzero a. This uses the nondegenerate trace pairing. In our case d=4 and p≥509, an elementary check is that \(\operatorname{Tr}(1)=4\ne0\), so every nonzero multiplier pairs nontrivially with its inverse.

For completeness, on a multiplicative coset of size \(M=t/g\) each nontrivial additive-character sum has magnitude at most \(p^{d/2}\). Expand its indicator using the multiplicative characters trivial on the subgroup. The trivial multiplicative term is −1 and the others are ordinary Gauss sums of magnitude \(p^{d/2}\); the latter identity follows by expanding the squared magnitude, setting \(x=uy\), and using additive orthogonality. There is no estimate depending on a guessed primitive element order.

The joint indicator \({\bf1}_{\operatorname{Tr}(ay)=r}{\bf1}_{\operatorname{Tr}(a\beta y)\ne0}\) has main Fourier coefficient \((p-1)/p^2\). At first-frequency nonzero and second zero the magnitude is \((p-1)/p^2\); at each nonzero second frequency it is \(1/p^2\). Independence means all these terms are genuinely nontrivial. Thus the number of good phases is at least
\[
 \frac{p-1}{p^2}\bigl(M-(2p-1)p^{d/2}\bigr)>0 .
\]
Counting the two conditions together avoids paying separate errors for a whole trace fiber and a removed subfiber.

## Appending clocks without pairwise-only reasoning

Suppose previous constraints have one common progression \(j\equiv c\pmod L\) and \(p\nmid L\). If \(g\) is a multiple of \(\gcd(t,L)\) dividing t, the criterion supplies a regular phase meeting the old progression. The [unit-slope lifting rule](chan_pak_single_graft_odd_prime_clock_obstructions_20261210.md#the-local-phase-test) refines that phase to one residue modulo \(tp^{e-1}\) for a specified output mod \(p^e\). Its overlap with L is unchanged, so generalized CRT again gives one common progression, not merely a set of pairwise overlaps.

Start with 2,3,5,37,41 as before, then add 53 using Euclid's period 148876 and phase partition mod 52, independently replayed below. For the rest, let g contain the entire part of t supported on primes already available in the old time modulus. This is an upper bound for the actual gcd, even when earlier exponents can grow without bound. The table has d=4 throughout; each row has strictly \(t/g>p^2(2p-1)\) and nonscalar B modulo p.

~~~text
p       period t             g
509       67122964560       240
653      181824635280       240
691       37998017560        40
1031    1129886087520       480
1283     677402248980        60
1579    1036041780680        40
1811     537828491892        12
1831    3746555086240       160
~~~

The replay checks irreducibility (a reducible quartic has a factor of degree 1 or 2), the exact order by prime factor removal from \(p^4-1\), the nonscalar derivative using the matrix mod \(p^2\), and all time-overlap conditions. For these p, modular products and the displayed period integers are exact in JavaScript number arithmetic. No claim is made that this sufficient inequality is necessary, or that indefinitely many primes satisfy it for this seed.

```javascript

const K=[5,-5,27,-22,1,-1,6,-6,5,-4,29,-20,1,-1,7,-6], I=K.map((_,i)=>+(i%5===0));
const mod=(x,p)=>(x%p+p)%p, gcd=(a,b)=>b?gcd(b,a%b):a;
function mul(A,B,p){return A.map((_,j)=>{let s=0;for(let k=0;k<4;k++)s+=A[4*(j>>2)+k]*B[4*k+j%4];return mod(s,p);});}
function power(t,p){let A=K,B=I;for(;t;t=Math.floor(t/2),A=mul(A,A,p))if(t%2)B=mul(A,B,p);return B;}
function factors(n){let s=[];for(let d=2;d*d<=n;d++)if(n%d===0){s.push(d);while(n%d===0)n/=d;}if(n>1)s.push(n);return s;}
function polyMul(a,b,p){let c=Array(7).fill(0);for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[i+j]=mod(c[i+j]+a[i]*b[j],p);
 const f=[8,-31,37,27];for(let k=6;k>=4;k--)for(let j=0;j<4;j++)c[k-4+j]=mod(c[k-4+j]+c[k]*f[j],p);return c.slice(0,4);}
function xp(t,p){let a=[0,1,0,0],b=[1,0,0,0];for(;t;t=Math.floor(t/2),a=polyMul(a,a,p))if(t%2)b=polyMul(a,b,p);return b;}
function pgcd(a,b,p){const clean=v=>{while(v.length&&v.at(-1)===0)v.pop();return v;};a=clean(a.slice());b=clean(b.slice());while(b.length){let inv=1;while(inv*b.at(-1)%p!==1)inv++;while(a.length>=b.length){let q=a.at(-1)*inv%p,d=a.length-b.length;for(let i=0;i<b.length;i++)a[d+i]=mod(a[d+i]-q*b[i],p);clean(a);}[a,b]=[b,a];}return a.length-1;}
function irreducible(p){const f=[-8,31,-37,-27,1].map(x=>mod(x,p));return [p,p*p].every(t=>{const q=xp(t,p);q[1]=mod(q[1]-1,p);return pgcd(f,q,p)===0;});}
function primeOrder(p){let t=p**4-1;for(const l of factors(t))while(t%l===0&&power(t/l,p).every((x,i)=>x===I[i]))t/=l;return t;}
function shared(t,P){for(const q of factors(t))if(!P.includes(q))while(t%q===0)t/=q;return t;}
function nonscalar(p,t){const M=power(t,p*p).map((x,i)=>mod((x-I[i])/p,p));return M.some((x,i)=>x!==(i%5===0?M[0]:0));}
const L=[2,3,5,13,19,37,41,137,1723];

function trialPrime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
function check53(){
 const p=53,t=148876,G=52,M=power(t,p*p),A=M.slice(0,4).map((x,i)=>mod((x-I[i])/p,p));
 if(M.some((z,i)=>mod(z-I[i],p)))throw Error("53 period");
 let x=[1,0,4,1],R=Array.from({length:G},()=>new Set());
 for(let j=0;j<t;j++){
  if(mod(A.reduce((s,v,i)=>s+v*x[i],0),p))R[j%G].add(x[0]);
  const [a,b,c,d]=x;
  x=[mod(5*a-5*b+27*c-22*d,p),mod(a-b+6*c-6*d,p),
     mod(5*a-4*b+29*c-20*d,p),mod(a-b+7*c-6*d,p)];
 }
 if(R.some(s=>s.size!==p))throw Error("53 coverage");
}
check53();
L.push(53,7,409);
const bank=[
 [509,67122964560,240],[653,181824635280,240],[691,37998017560,40],
 [1031,1129886087520,480],[1283,677402248980,60],[1579,1036041780680,40],
 [1811,537828491892,12],[1831,3746555086240,160]
];
for(const [p,t,g] of bank){
 if(!trialPrime(p)||L.includes(p)||!irreducible(p)||primeOrder(p)!==t||shared(t,L)!==g
    ||!nonscalar(p,t)||t/g<=p*p*(2*p-1))throw Error([p,"field or clock certificate"]);
 L.push(p,...factors(t));
}
console.log({jointPrimes:[2,3,5,37,41,53,...bank.map(x=>x[0])]});

```

## Archive transfers

- [March Paley/interval sum-product notebook](https://github.com/eliottcassidy2000/math/commit/6726a7da8e6c7132401d13c2d4b337ecbee7aba4) suggested asking how an additive test reads a multiplicatively closed orbit. The Gauss bound here is proved for the actual orbit coset; the tournament maximization heuristic is not used.
- [June Ramanujan primitive-period scheduler](https://github.com/eliottcassidy2000/math/commit/59d6a2bdfdcc4551d178f2b7eb2c18336d71a54f) suggested retaining the actual primitive period rather than paying for a large ambient modulus. Here the phase loss is determined by the supported part of the orbit period.
- [July Jordan-totient coincidence identity](https://github.com/eliottcassidy2000/math/commit/1f58f54a9db21cc7bfb49d42d2d370bc84c70073) suggested summing the desired joint observation in the character basis before bounding the unwanted part. This gives the \(2p-1\) threshold in one pass, without replacing compatible phases with unrelated marginals.
