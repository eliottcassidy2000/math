# Sharp crossover range at fixed logarithmic odd weight

[Shannon's growing-factor profile](https://github.com/eliottcassidy2000/math/commit/094e07bd92aaad971d298ec712b8af37441de4bc) gives different leading Rényi crossovers for three sequences of the same logarithmic size. This note gives **the sharp range of all possible limits**, with no finite-profile hypothesis. These are the modular tables \((u,v)\mapsto(u,uv)\) and \((u,v)\mapsto(u,v^2)\), not an elliptic-orbit claim.

Write the modulus as \(2^B d_B\), \(d_B\) odd, and suppose \(\log d_B/(B\log 2)\to\rho>0\). Let \(z_B=B(m_B-2)\log 2\), using the unique crossover of [the odd-factor extension](https://github.com/eliottcassidy2000/math/commit/c5761382e1cd2104b17e71faffa8957a907446b2). All limit points lie in \([z_-(\rho),z_+(\rho)]\), where the endpoints are the positive roots of
\[
 \frac{1+e^{z/2}}4\,\frac{1+e^{\rho z}}2=1,
 \qquad
 \frac{1+e^{z/2}}4\,e^{\rho z/4}=1
\]
respectively. Every value between them is attained by a suitable sequence. At \(\rho=1\) the range is **[0.7952720572…, 1.2848446495…]**; the latest crossover is later than all three examples in the motivating note.

Write \(w_i=a_i\log p_i\) for the logarithmic weights of odd prime powers and \(W=\sum_iw_i\). The extremal profiles are exact:
* The early endpoint is attained along a sequence **iff** one prime of exponent one carries \(1-o(1)\) of \(W\).
* The late endpoint is attained **iff** \(\max_i w_i=o(W)\) and, for every fixed \(K\), the powers of exponent at most \(K\) carry \(o(W)\).
The same characterizations hold along a given subsequence.

## Uniform ideal factors

Put \(\epsilon=z/(B\log2)\), \(x_i=\epsilon w_i\) and \(q=\exp(x_i/a_i)\). For a prime power of exponent \(a\) define
\[
 g_a(x)=\frac{\sum_{j=0}^{a}q^j}{2\sum_{0\le j<\lceil a/2\rceil}q^j+
                                        \mathbf1_{2\mid a}q^{a/2}},\qquad
 g_\infty(x)=\frac{1+e^{x/2}}2.
\]
Uniformly for \(z\) in a bounded nonnegative range, the log of the total odd moment ratio differs from \(\sum_i\log g_{a_i}(x_i)\) by \(o(1)\).

To verify the uniform statement, divide the exact local multiplication and square moments in Shannon's formula by \(1-1/p\). Ignoring a factor \(2^\epsilon\) on the nonzero-square terms for a moment, each numerator or denominator is its ideal sum plus a weight \(\delta=1/(p-1)\) at a single endpoint. Both ideal sums have weight \(a+1\) at \(q=1\), so normalize each into a probability distribution. Adding the endpoint changes that distribution by a mixture of size \(\delta/(a+1+\delta)\). The Laplace test is contained in \([1,e^x]\), so its log changes by at most \(O(x\delta/(a+1))\) for bounded \(x\); the omitted \(2^\epsilon\) changes the log by at most \(\epsilon\log2\). The total per-factor error is \(O(\epsilon[1+\log p/(p-1)])=O(\epsilon)\), uniformly. The number of distinct odd primes is \(o(B)\): at least half of \(k\) distinct primes exceed \(k/2\), whereas \(W=O(B)\). The claimed uniform approximation follows. No convergence of individual prime factors was used.

## The two sharp inequalities and their equality profiles

For odd \(a=2k+1\), \(g_a=(1+q^{k+1})/2\) exactly. For even \(a=2k\), split the numerator as \((1+q^k)\sum_{j<k}q^j+q^{2k}\). The quotient is a weighted average of \((1+q^k)/2\) and \(q^k\). In particular
\[
 g_\infty(x)\le g_a(x)\le g_1(x).
\]
The lower factor is at least \(e^{x/4}\) by AM–GM. For the upper factors, \(g_1(x)g_1(y)\le g_1(x+y)\), strictly if both arguments are positive. Thus their product is between \(e^{\epsilon W/4}\) and \(g_1(\epsilon W)\). Combine with the locally uniform dyadic factor \((1+e^{z/2})/4\) from the cited work. Both envelope curves are strictly increasing from \(1/2\); testing just below \(z_-\) and above \(z_+\) traps the unique finite crossover.

For the early endpoint, fix a positive \(z\) and set \(X=\sum_i x_i\). If \(\max x_i\le X-\eta\) with \(\eta>0\), strict convexity of \(f(x)=\log g_1(x)\) gives \(\sum_i f(x_i)\le X f(X-\eta)/(X-\eta)<f(X)\): the ratio \(f(x)/x\) is strictly increasing. A single dominant prime power with exponent at least 2 also has a uniform deficit at its positive limiting weight. Indeed even exponents satisfy \(g_a(x)\le e^{x/2}<g_1(x)\); odd exponents at least 3 have \(g_a(x)\le(1+e^{2x/3})/2<g_1(x)\). Conversely a dominant prime of exponent one gives the upper factor directly, since the residual weight tends to zero.

For the late endpoint, any factor bounded away from zero gives a strict surplus \(\log g_\infty(x)-x/4>0\). When all factors are small, use
\[
 \log g_a(x)=x\left(\frac14+\frac{1}{4(a+\mathbf1_{2\mid a})}\right)+O(x^2)
\]
uniformly in \(a\). The derivative follows from the odd formula and, in the even case, the weight \(1/(a+1)\) of \(q^k\) at zero. Uniform second-derivative control follows by expressing both logs as log moment-generating functions of variables in \([0,1]\). The total remainder is \(O(\max x_i\sum x_i)=o(1)\); hence the surplus vanishes exactly when bounded exponents have negligible weight. These log gaps at the proposed endpoints are equivalent to crossover gaps: the ideal-factor curves are uniformly Lipschitz on compact \(z\)-ranges since their log-derivatives in \(x\) are bounded, and the uniform approximation transfers to the actual ratio.

## Attaining the entire interval

Put a proportion \(\theta\in[0,1]\) of odd weight on one large prime of exponent one, and distribute the rest almost equally over a growing number of distinct primes with growing exponents and negligible individual weights. For example, choose the number of auxiliary primes to grow sufficiently slowly that the sum of their log primes and the number of primes times the largest log prime are \(o(B)\); round the desired equal weights to multiples of those log primes. For the large prime use a sequence of odd primes tending to infinity and choose \(B\) on the corresponding logarithmic scale; the pure dust case can use arbitrary sufficiently large \(B\). The resulting odd curve is
\[
 g_1(\theta\rho z)\,e^{(1-\theta)\rho z/4}.
\]
It increases strictly in \(\theta\) for every \(z>0\), so its unique positive crossover travels continuously and strictly between the advertised limits.

## Archive draws and diagnostic replay

* [Prime support compression for affine Gray costs](https://github.com/eliottcassidy2000/math/commit/24c1e75b7e90e04a6672c5f07a3d01f5aa4d0113) suggested asking when one prime really dominates rather than treating total log weight as the whole profile.
* [The failure of raw fragmentation–divisibility complementarity](https://github.com/eliottcassidy2000/math/commit/ba463ac593929f66be465b2a1655e02edc14b12e) suggested deriving the uniform factor error before moving between coarse and fragmented modes.
* [Superadditive multiscale product defect](https://github.com/eliottcassidy2000/math/commit/1be4556f53b827b02633e5dfa84501581b3fcf1f) suggested using a strict product inequality to distinguish the endpoint from ordinary nearby cases.

The replay checks 5,880 local instances and 9,000 synthetic weight profiles numerically, as diagnostics for the analytic bounds, not as their proof.

```js

function root(f){
 let l=0,u=5;for(let j=0;j<70;j++){const m=(l+u)/2;if(f(m)<0)l=m;else u=m;}return (l+u)/2;
}
const logG=x=>Math.log((1+Math.exp(x))/2), D=z=>logG(z/2)-Math.log(2);
function ideal(a,x){
 const q=Math.exp(x/a);let A=0,S=0;
 for(let j=0;j<=a;j++)A+=q**j;
 for(let j=0;2*j<a;j++)S+=2*q**j;
 if(a%2===0)S+=q**(a/2);
 return Math.log(A/S);
}
function actual(p,a,eps){
 const c=1-1/p,q=Math.exp(eps*Math.log(p));let A=q**a,S=0;
 for(let j=0;j<a;j++)A+=c*q**j;
 for(let j=0;2*j<a;j++)S+=2**(1+eps)*c*q**j;
 S+=p**(Math.floor(a/2)-Math.ceil(a/2))*q**Math.floor(a/2);
 return Math.log(A/S);
}
const assert=(ok,x)=>{if(!ok)throw Error(JSON.stringify(x))};
let local=0, profiles=0;
for(const p of [3,5,7,11,17,101,997])for(let a=1;a<=120;a++)for(const x of [0,1/32,1/8,1/2,1,2,3]){
 const eps=x/(a*Math.log(p)),g=ideal(a,x);
 assert(logG(x/2)-1e-13<=g&&g<=logG(x)+1e-13,[p,a,x]);
 assert(Math.abs(g-actual(p,a,eps))<=eps*(Math.log(2)+2*Math.exp(3)*Math.log(p)/(p-1))+1e-13,[p,a,x,"uniform"]);
 local++;
}
let seed=3045981;
function rnd(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>12)%n;}
for(let j=0;j<9000;j++){
 const weights=Array.from({length:1+rnd(20)},()=>[1+rnd(100),1+rnd(40)]);
 const total=weights.reduce((s,[x])=>s+x,0);
 const z0=root(z=>D(z)+logG(z)),z1=root(z=>D(z)+z/4);
 const size=z=>weights.reduce((s,[x,a])=>s+ideal(a,z*x/total),0);
 assert(D(z0)+size(z0)<1e-11&&D(z1)+size(z1)>-1e-11,weights);
 profiles++;
}
const limits=[root(z=>D(z)+logG(z)),root(z=>D(z)+z/4)];
const spectrum=[0,.25,.5,.75,1].map(u=>root(z=>D(z)+logG(u*z)+(1-u)*z/4));
({local,profiles,limits,spectrum});

```
