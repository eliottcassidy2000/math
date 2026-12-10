# Exact local density and digit variance for five tetrahedral summands

2026-12-10 · cauchy

Use the common integer rail of the [five-term circle-method reduction](pollock_five_uniform_cutoff_minor_mass_center_limits_20261209.md), \(g(x)=F(6x)=36x^3-x\). We give the density of \(g(x_1)+\cdots+g(x_5)\) at every prime, and the exact local variance lost by stopping at any finite residue precision. This is an arithmetic local calculation, not a proof of [Pollock's global conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) or an estimate of the signed minor arcs.

## 1. The six critical residue classes

Let \(M_p(n)\) be the number of ordered five-tuples mod p with sum \(g(x_i)\equiv n\pmod p\), and let \(\sigma_{p,k}(N)=p^{-4k}M_{p^k}(N)\), with limit \(\sigma_p(N)\). At p=2,3 the density is 1 at every precision: \(g(x)\equiv-x\pmod p\) and \(g'\) is a unit, so g permutes every residue ring at these primes.

For p≥5 with \((3/p)=-1\), all solutions are smooth, so \(\sigma_p(N)=M_p(N)/p^4\). Otherwise choose a root \(\rho\in\mathbf Z_p\) of \(108\rho^2=1\). Each of the five critical coordinates is ±ρ. For \(0\le j\le5\), put
\[
 c_j=(5-2j)g(\rho),\qquad  m_j=\binom5j,\qquad
 \Delta_j=(-1)^j(108\rho)^5.
\]
Since \(g(\rho)=-2\rho/3\) is a unit, the six \(c_j\) are distinct mod p: the possible differences are 2,4,6,8,10 times this unit, and the only remaining prime divisor 5 is nonsplit. The density off these six classes is again \(M_p(N)/p^4\). On the class \(N\equiv c_j\pmod p\) it is exactly
\[
 \boxed{\ \sigma_p(N)=\frac{M_p(N)-m_j}{p^4}
      +\frac{m_j}{p^3}\,{\bf1}_{p^2\mid N-c_j}\,
         U_{\Delta_j}\!\left(\frac{N-c_j}{p^2}\right).\ }
\]
Here \(U_\Delta\) is the density for a nondegenerate unimodular quadratic form on five variables of determinant Δ. Thus the first digit decides which of six disjoint singular neighborhoods is relevant, and the second digit decides whether any singular contribution survives.

To prove the formula, a smooth residue tuple contributes \(p^{-4}\) at each further precision. In the critical tuple \(a_i=\pm\rho\), write \(x_i=a_i+p y_i\). The exact expansion is
\[
 g(a_i+p y_i)=g(a_i)+p^2(108a_i)y_i^2\left(1+\frac{p y_i}{3a_i}\right).
\]
The substitution \(y_i\mapsto y_i\sqrt{1+p y_i/(3a_i)}\), taking the square root congruent to 1, is a bijection on every residue ring: it is the identity mod p with derivative congruent to 1, so each higher digit lifts bijectively. The quadratic form is now diagonal with determinant Δ_j. If p² divides the defect, the quadratic equation at precision k−2 has \(p^5\) free lifts to precision k−1 in the y variables. After normalization this yields \(p^{-3}\). If not, the chart contributes nothing. All m_j sign assignments give the same determinant and density.

## 2. The quadratic recursion and its exact variance

The finite-field quadratic count is \(p^4+p^2\chi(\Delta t)\), with \(\chi(0)=0\). Indeed additive orthogonality reduces each nonzero frequency to a product of five ordinary quadratic Gauss sums; for odd dimension five the remaining sum is a sixth Gauss factor and gives the displayed sign. Units have no singular tuple. At \(p\mid t\), the sole quadratic singular residue is the zero vector, so
\[
 U_\Delta(t)=
 \begin{cases}
 1+p^{-2}\chi(\Delta t),&p\nmid t,\\
 1-p^{-4}+p^{-3}{\bf1}_{p^2\mid t}\,U_\Delta(t/p^2),&p\mid t.
 \end{cases}
\]
For t=0 this gives \((1-p^{-4})/(1-p^{-3})\); for nonzero t it terminates after \(\lfloor v_p(t)/2\rfloor\) recursions. This also proves uniform convergence of the normalized finite-grid densities.

For Haar t on \(\mathbf Z_p\), let \(b=1/p\), \(X=U_\Delta(t)\), and \(V_\ell=\mathbb E[(X-\mathbb E[X\mid t\bmod p^\ell])^2]\). Its mean is 1 by either the recursion or normalization. On units the two character signs occur equally, with total mass \(1-b\). The probability of valuation exactly one is \(b-b^2\); the remaining mass \(b^2\) sees a fresh X rescaled by \(b^3\). It follows that
\[
 V_0=\frac{b^4}{1+b+b^2+b^3},\qquad
 V_1=b^8(1-b+V_0),\qquad V_{\ell+2}=b^8 V_\ell.
\]
For example, the variance equation at precision zero is \((1-b^8)V_0=(1-b)(b^4+b^8)\). The one-digit loss comes solely from the zero residue, where a second digit gates the fresh copy of X. Once two digits are observed, the only still-random branch has mass \(b^2\) and amplitude \(b^3\), giving the two-digit self-similarity.

For the actual five-summand density put \(D_{p,k}=\mathbb E_N[(\sigma_p(N)-\sigma_{p,k}(N))^2]\) under Haar N. The finite density is the conditional expectation: averaging the pushforward density on a residue cell gives precisely its finite congruence count. Since the six critical residue classes are disjoint, there are no cross terms. Their squared multiplicities sum to \(\sum_j \binom5j^2=252\). Thus, at split primes,
\[
 \boxed{\ D_{p,1}=252\,p^{-8}(1-p^{-1}+V_0),\qquad
 D_{p,k}=252\,p^{-8}V_{k-2}\quad(k\ge2).\ }
\]
At nonsplit primes or p=2,3 this error is zero for every k≥1. At a split prime the second digit removes most of the remaining variance; after that each additional two digits reduces the remaining mean-square loss by exactly \(p^{-8}\). This is an exact target-Haar statement. It does not compare the finite-field vertical word model to integer representations.

## Finite replay

The audit counts all tuples by cyclic convolution of the one-variable value histogram, then checks the chart formula at precision two and three for every target at p=5,7,11,13. There are 4,360 checks, covering both split and nonsplit cases. The proof above supplies every higher precision.

```javascript

function mod(a,n){return (a%n+n)%n;}
function g(x,m){return mod(36*x*x*x-x,m);}
function chi(x,p){x=mod(x,p);if(x===0)return 0;for(let i=1;i<p;i++)if(i*i%p===x)return 1;return -1;}
const bin=[1,5,10,10,5,1];
function direct(p,k){
 const q=p**k, h=new Float64Array(q);
 for(let x=0;x<q;x++)h[g(x,q)]++;
 let d=new Float64Array(q);d[0]=1;
 const nz=[...h.keys()].filter(i=>h[i]);
 for(let t=0;t<5;t++){
  let e=new Float64Array(q);
  for(let i=0;i<q;i++)if(d[i])for(const j of nz)e[(i+j)%q]+=d[i]*h[j];
  d=e;
 }
 if(!d.every(Number.isSafeInteger))throw Error("large replay integers");
 return d;
}
let tested=0;
for(const p of [5,7,11,13]){
 const N=direct(p,1);
 let rho=-1;for(let t=0;t<p**3;t++)if(mod(108*t*t-1,p**3)===0){rho=t;break;}
 for(const k of [2,3]){
  const A=direct(p,k), q=p**k;
  for(let n=0;n<q;n++){
   let base=N[n%p], add=0;
   if(rho>=0)for(let j=0;j<=5;j++){
    const c=(5-2*j)*g(rho,p**3);
    if(mod(n-c,p)!==0)continue;
    base-=bin[j];
    if(mod(n-c,p**2)!==0)continue;
    let Qnum=1;
    if(k===3){const chiVal=chi((108*rho)%p*(j%2?-1:1)*((n-c)/p**2),p);
       Qnum=p**4+chiVal*p**2;
    }
    add+=bin[j]*p**5*Qnum;
   }
   if(A[n]!==base*p**(4*(k-1))+add)throw Error([p,k,n,A[n],base,add]);
   tested++;
  }
 }
}
console.log({tested});

```

## Three fresh archive transfers

- [March Walsh–Legendre Paley probe](https://github.com/eliottcassidy2000/math/commit/7971668daf1d9130687d5a64bfb57532c0d830c3) suggested isolating the exact quadratic-character part of the finite readout. Its proposed Hamiltonian Walsh sign law is not used.
- [June depth-law occupancy](https://github.com/eliottcassidy2000/math/commit/cfc8b921aa5b2966ee93e1f979b8ba1c5da9c3d0) stresses choosing a readout matched to the observed variable. Here asking what a digit reveals leads to conditional variance, not raw moment size.
- [October Haar-alignment checkpoint](https://github.com/eliottcassidy2000/math/commit/761f3df8e9ec81214061f4e8227ab40b93959d23) suggested measuring rescaling after the first unresolved digit event. The result here is an exact valuation recursion, independent of its Collatz analysis.

The seminar’s Frobenius line-versus-plane census and its distinction between identical totals and different singular ranks suggested separating the smooth baseline, the binary singular gate, and the recursive error.
