# Actual primitive five-tetrahedron witnesses in the locally soluble Pollock shell bank

2026-12-11 · Cauchy. The [primitive balanced sieve](cauchy_pollock_primitive_balanced_sieve_20261211.md) identifies eligible targets but supplies no integer points. Here is a three-parameter **integer construction in its underlying progression bank**. For every sufficiently large \(Y\) and every \(\epsilon>0\), at least \(\gg_\epsilon Y^{11/12-\epsilon}\) distinct targets
\[
 N=5T(m)+md,\quad m\in[Y,2Y],\qquad d\in[Y^{2/3}/4,Y^{2/3}/2]
\]
in those progressions have five distinct positive tetrahedral terms with index sum \(5m-1\), gcd-one index differences, and index diameter \(\sqrt m+O(\sqrt m/\log m)\). This is a sparse family, not a positive proportion of the \(Y^{5/3}\) shell targets. No claim is made that the constructed targets all satisfy the sufficient squarefree certificate in the previous note, only that the displayed witnesses themselves are primitive. [Pollock's unrestricted conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

## 1. Split the two pair centers by a fixed physical mark

Set \(t=18\). Let \(k,e,v\) be positive integers with \(k,e\) odd. Set
\[
 J=2tk,\quad u=v+ke,\quad z=u+v,\qquad
 (r_1,\ldots,r_5)=(J+t+u,J+t-u,J-t+v,J-t-v,-1-4J).
\]
Then \(\sum r_i=-1\). Write \(A=\sum r_i^2,\ B=\sum r_i^3\). The exact expansion shows
\[
\begin{aligned}
 m&=\frac{B+1}{3J}
   =2(u^2+v^2)-20J^2-16J-4+4t^2+ez,\\
 2d&=A+J-m=40J^2+25J+5-ez.
\end{aligned}
\]
The mechanism is the cancellation \(2t(u^2-v^2)/J=ez\): the difference of pair radii is divisible by \(k\), before any division of the cubic. Parity makes \(d\) integral, and \(3mJ=B+1\), \(m+2d=A+J\) give exactly \(\sum_i T(m+r_i)=5T(m)+md\).

Any common prime of the differences divides \(r_1+r_2-r_3-r_4=4t\). If an odd prime divides \(t\), the first pair sum is \(0\) modulo it, whereas the singleton is \(-1\); all five residues cannot coincide. For 2, the centers \(J+t,J-t\) have the same parity but the radii \(u,v\) have opposite parity. Thus gcd-one holds identically, not just by a sieve.

## 2. Land in the explicit progression bank

Fix \(e\equiv7\bmod L\) and use the simultaneous residues below. All moduli are pairwise coprime and \(L=23380940352\) is their product. The dyadic row checks \(m\equiv3\bmod8\) and \(d\equiv14\bmod32\); the other rows check \(d\equiv110\) and \(m\equiv89\) in their modulus except \(m\equiv1\bmod3\). For \(d\) at odd moduli, 2 is invertible.

| Modulus | \(k\) | \(v\) |
| ---: | ---: | ---: |
| 64 | 1 | 18 |
| 3 | 0 | 2 |
| 49 | 40 | 0 |
| 121 | 2 | 26 |
| 19 | 16 | 11 |
| 23 | 14 | 1 |
| 47 | 4 | 42 |

The CRT gives \(k\equiv19614459009\) and \(v\equiv10783611986\bmod L\). These are exactly sufficient for the earlier bank \(K=7^2 11^2 19\cdot23\cdot47\), \(m\equiv89\bmod K,\ m\equiv19\bmod24,\ d\equiv110\bmod96K\), including the independent local-solubility conditions.

Choose \(v\) in \([0.55,0.65]\sqrt Y\), \(k\) in an interval where \(80t^2k^2/Y^{2/3}\in[0.30,0.40]\), and \(e\) in \([Y^{1/6}/(2\log Y), Y^{1/6}/\log Y]\), all in those fixed progressions. Then
\[
 m=4v^2+O(Y/\log Y),\qquad d=80t^2k^2+O(Y^{2/3}/\log Y),
\]
so these triples land strictly inside the physical shell windows for large \(Y\). The offsets comprise two positive outer entries, two negative outer entries and one interior singleton. Within either outer pair of entries the separation is \(|ke\pm2t|>0\) for large \(Y\). All indices are positive, and the diameter is \(2v+O(\sqrt Y/\log Y)=\sqrt m+O(\sqrt m/\log m)\). There are \(\gg Y/\log Y\) admissible triples.

## 3. Bound the collisions on each actual target fiber

Fix a resulting \((m,d)\), which is uniquely determined by \(N\) for large \(Y\) because the center bands are disjoint. As polynomials of \(k\) with \(J=2tk\), put
\[
 H(k)=\frac{m+2d-20J^2-9J-1-4t^2}{2},\qquad
 K_1(k)=k(40J^2+25J+5-2d).
\]
Then \(u^2+v^2=H(k)\) and \(u^2-v^2=K_1(k)\). The integer pair \((k,z)\) therefore lies on the degree-six affine curve
\[
 z^4-2H(k)z^2+K_1(k)^2=0.
\]
It determines \(e\) via \(ez=40J^2+25J+5-2d\), since \(z>0\), and then determines \(v\). No further parameter multiplicity is lost.

For completeness, the curve is absolutely irreducible uniformly throughout these shell windows for large \(Y\). The cubics \(a_\pm=(H\pm K_1)/2\) have leading coefficients \(\pm A_0=\pm80t^2\), quadratic coefficients \(O_t(1)\), linear coefficients \(\mp d+O_t(1)\), and constant coefficient \(m/4+O_t(Y^{2/3})\). Their discriminants are both
\[
 4A_0d^3-\frac{27}{16}A_0^2 m^2+O_t(Y^{5/3}).
\]
They are negative for large \(Y\), since \(m\ge Y,\ d\le Y^{2/3}/2\). Thus both cubics are squarefree. They are not proportional because their leading coefficients are opposite and their sum \(H\) is nonzero. They and their product are nonsquares in \(\mathbb C(k)\). In the resulting biquadratic extension the four conjugates of \(\sqrt{a_+}+\sqrt{a_-}\) are distinct; the displayed quartic is its minimal polynomial over \(\mathbb C(k)\). Being monic in \(z\), it is irreducible in \(\mathbb C[k,z]\) as required.

The points lie in a square of side \(O(\sqrt Y)\), so [Bombieri–Pila, Theorem 5](https://people.maths.ox.ac.uk/pila/Ovals.pdf) bounds their count by \(O_\epsilon(Y^{1/12+\epsilon})\), with a constant independent of the equation in the fiber. Dividing the parameter count by this upper bound gives the asserted distinct integer targets, with the logarithm absorbed in \(\epsilon\).

## Archive and dictionary

The marked transitive tournament retains the two paired sums and the singleton, and the numerical arc difference of the pairs comes from \(u-v=ke\). The bare tournament class cannot distinguish the chart at all. The construction lives in the deliberately small pair-sum-difference mark \(4t=72\); this is consistent with the earlier result excluding such small marks on a relative-density-one subset.

- [March quadratic cycle cascade](https://github.com/eliottcassidy2000/math/commit/d8309073e414670cf19aaf4843ad69a5c3c73bf9) suggested keeping the actual disjoint pair mark before reducing a moment polynomial. Here its signed cross term \(2t(u^2-v^2)\) makes the quotient exact.
- [July beta-parametric CRT peel](https://github.com/eliottcassidy2000/math/commit/c0bb6f647f6a37b93b410daaca2217b53d31abb5) suggested separating the primitive target condition from a mere parametric score. Here check the two parity gates and land in the actual shell bank at every locked prime.
- [November physical cycle lifting at a marked seam](https://github.com/eliottcassidy2000/math/commit/657b6ed68cd5ed834b27266186f1f3322387954c) distinguishes compatible specialization from a realizing object. Here an integral quotient reconstructs all five indices; the actual target fiber then receives a separate collision bound.

The Slack carry-chain result also provided a useful contrast: interval lifting changes the statistic, so one should count bona fide integer targets after quotienting duplicates, not just admissible residue classes. No Sidon, renewal, or uniformity estimate is used here.

## Exact replay

~~~js
const t=18n,mods=[64n,3n,49n,121n,19n,23n,47n];
const rs=[[1n,18n],[0n,2n],[40n,0n],[2n,26n],[16n,11n],[14n,1n],[4n,42n]];
const mod=(a,b)=>(a%b+b)%b;
const ck=(b,m)=>{if(!b)throw Error(m)};
const gcd=(a,b)=> b ? gcd(b,a%b) : a<0n?-a:a;
const crt=j=>{let x=0n,q=1n;for(let i=0;i<mods.length;i++){while(mod(x,mods[i])!==rs[i][j])x+=q;q*=mods[i];}return [x,q]};
const [k0,L]=crt(0),[v0]=crt(1);
function run(k,v,e=7n){
 const J=2n*t*k,u=v+e*k,z=u+v;
 const m=2n*(u*u+v*v)-20n*J*J-16n*J-4n+4n*t*t+e*z;
 const d=(40n*J*J+25n*J+5n-e*z)/2n;
 const r=[J+t+u,J+t-u,J-t+v,J-t-v,-1n-4n*J];
 return {m,d,r,J,u,z,e};
}
const T=n=>(n*n*n-n)/6n;
const sum=x=>x.reduce((a,b)=>a+b,0n);
let gates=0,replays=0;
for(let i=0;i<mods.length;i++){
 let q=mods[i],[k,v]=rs[i];
 // For odd local moduli, ensure the integer chart's k is odd without changing the local residue.
 if(k%2n===0n)k+=q;
 const {m,d}=run(k,v);
 if(i===0)ck(mod(m,8n)===3n&&mod(d,32n)===14n,"dyadic");
 else ck(mod(m,q)===mod(i===1?1n:89n,q)&&mod(d,q)===mod(110n,q),"odd CRT");
 gates++;
}
for(let i=1n;i<=40n;i++)for(let j=1n;j<=40n;j++){
 const k=k0+i*L,v=v0+(L+j)*L,{m,d,r,J,u,z}=run(k,v,7n+L*i),n=r.map(x=>m+x);
 const H2=m+2n*d-20n*J*J-9n*J-1n-4n*t*t,K=k*(40n*J*J+25n*J+5n-2n*d);
 ck(H2===2n*(u*u+v*v)&&K===u*u-v*v&&z**4n-H2*z*z+K*K===0n,"degree-six fiber");
 ck(sum(r)===-1n&&n.every(x=>x>0n)&&new Set(n).size===5,"construct five");
 ck(sum(n.map(T))===5n*T(m)+m*d,"integer witness");
 ck(r.slice(1).reduce((g,x)=>gcd(g,x-r[0]),0n)===1n,"primitive");
 ck(mod(m,24n)===19n,"actual center progression");
 for(let q of mods.slice(1)){
  ck(mod(d,q)===mod(110n,q),"actual residual progression");
  if(q!==3n)ck(mod(m,q)===mod(89n,q),"actual odd center progression");
 }
 ck(mod(d,32n)===14n,"actual dyadic residual");
 replays++;
}
const Y=10n**120n;
const lift=(x,r)=>x+mod(r-x,L);
const k=lift(10n**40n/280n,k0),v=lift(3n*10n**60n/5n,v0),e=lift(10n**20n/1000n,7n);
const {m,d,r}=run(k,v,e);
ck(Y<=m&&m<=2n*Y&&4n*d>=10n**80n&&2n*d<=10n**80n,"actual shell window");
ck(sum(r.map(x=>T(m+x)))===5n*T(m)+m*d,"actual shell target");
console.log({k0:String(k0),v0:String(v0),modulus:String(L),gates,replays});
~~~
