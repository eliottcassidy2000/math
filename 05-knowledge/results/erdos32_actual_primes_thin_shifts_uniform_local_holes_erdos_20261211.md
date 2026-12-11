# Thin shifts leave uniformly few local holes for the actual primes

**PROVED unconditionally for the actual primes; the cofinite statement of [Erdős #32](https://conjectures.io/problems/erdos32-erdos-32) remains OPEN.** For every nondecreasing \(F\ge1\) with \(F(X)\le\log X\) eventually, there exists \(A\subset\mathbb N\) with
\[
 A(X)=O(F(X)\log X).
\]
Uniformly for all sufficiently large \(X\), for every finite arithmetic progression \(J\subset[X,2X]\cap\mathbb Z\), of step \(q\ge1\) and cardinality \(Y\ge1\), the same \(A\) obeys
\[
 |J\setminus(\mathbb P+A)|
 \ \ll\ Y\min\!\left(1,\frac{q}{\varphi(q)}
                 \frac{\log X}{F(X^{2/3})\log(2Y)}\right).
 \tag{1}
\]
For singletons use \(q=1\). No dependence on the residue of \(J\) is imposed. In particular, for every prescribed function \(H(X)\to\infty\) there exists \(A(X)=o(\log^2 X)\) for which, eventually, **every** \(J\subset[X,2X]\) of at least \(H(X)\) consecutive integers contains an integer in \(\mathbb P+A\). The same \(A\) works for each fixed step \(q\), with the onset allowed to depend on \(q\). More quantitatively, \(A(X)=O(\log^{1+\alpha} X)\), \(0<\alpha<1\), allows no completely missed progression \(J\) with more than \(\exp(O((q/\varphi(q))(\log X)^{1-\alpha}))\) terms.

[Ruzsa's almost-complement theorem](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8638.pdf) gives density one with \(A(X)=O(\omega(X)\log X)\) for arbitrarily slowly divergent \(\omega\). The conclusion here concerns an exceptional-set upper bound **in every local progression**, not a new global density-one order. [Radomskii's cofinite lower bound and block theorem](https://arxiv.org/html/2610.14127v2) concern forcing missed blocks, in a different cardinality regime. No improvement to that lower bound is claimed.

## 1. A stopped covering inequality

Let \(J\) be a finite target set of \(Y\) points. Independently sample \(k\) covering sets, each from the same finite distribution. Each fixed point of \(J\) has inclusion probability at least \(p\) in a sample. Each possible sample intersects \(J\) in at most \(M\) places. No independence across points of a single sample is required. If \(U_k\) is the number still uncovered after \(k\) samples, then for \(0<\delta\le1\),
\[
 \Pr(U_k\ge\delta Y)
 \le \exp\left((\log2)Y/M-\frac{kp\delta Y}{2M}\right).
 \tag{2}
\]
Indeed, before a step whose current residual has size at least \(\delta Y\), put \(Z_i=D_i/M\), where \(D_i\) is the actual number newly covered. Once the residual drops below \(\delta Y\), use \(Z_i=1\) at all subsequent steps. Then \(0\le Z_i\le1\), and the conditional mean is at least \(p\delta Y/M\), by summing marginal inclusion probabilities over the *actual remaining set*. This lower bound is at most 1 because even the total expected coverage of \(J\) is at most \(M\). Consequently the expected product \(\prod_{i\le k}(1-Z_i/2)\) is at most \(\exp(-kp\delta Y/(2M))\), by iterated conditioning. On \(U_k\ge\delta Y\) the padded steps never occur, and \(\sum Z_i\le Y/M\). Concavity gives \(\log(1-z/2)\ge -z\log2\) on \([0,1]\), so the product is at least \(2^{-Y/M}\). This proves (2).

This stopping step matters: bounding the expectation of the final number of holes alone cannot give a union bound over polynomially many windows for arbitrarily slow \(F\).

## 2. Real-prime inputs

Take \(N_j=\lfloor\exp((5/4)^j)\rfloor\), \(L_j=\log N_j\), \(M_j=\lfloor N_j/4\rfloor\), and sample shifts uniformly from \([M_j,2M_j)\cap\mathbb Z\). The target shell is \([N_j,N_{j+1})\). For a shell target \(n\), the possible differences \(n-a\) form a consecutive interval of length \(M_j\), at height comparable to \(n\), with \(M_j\gg n^{4/5}\). The [short-interval PNT of Huxley](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173) (any fixed exponent above \(7/12\) suffices) gives point inclusion probability at least \(p_j=b/L_j\) for an absolute \(b>0\), uniformly in the shell.

In a shell progression \(J\) of step \(q\) and cardinality \(Y\), a single shift represents at most
\[
 M=C\,\frac{q}{\varphi(q)}\frac{Y}{\log(2Y)}
\]
points for an absolute \(C\). If \(n-a\) has reduced residue modulo \(q\), this is [Montgomery–Vaughan Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) on an interval of length \(qY\) in that residue, with the cases \(Y=1,2\) absorbed into \(C\). For a nonreduced residue class at most one prime is possible, namely its common prime divisor if the gcd is itself prime. The result includes \(q=1\).

Use \(k_j=\lceil L_jF(M_j)\rceil\) samples and set
\[
 \delta_J=C_0\frac{q}{\varphi(q)}
                  \frac{L_j}{F(M_j)\log(2Y)}.
\]
For \(\delta_J\ge1\) the desired estimate is automatic. Otherwise, (2) has exponent at most \(-6L_j\) for large enough absolute \(C_0\): its positive term is \(O(\log(2Y))=O(L_j)\), and the negative term is at least \((bC_0/(2C))L_j\). There are \(O(N_{j+1}^3)\) candidate progressions in the shell (start, step and length; singletons counted separately), so a union bound gives strictly positive probability that one sampled bank passes them all. Fix one such bank per shell and take its union as \(A\). Repeated sampled shifts cost only one when put in \(A\).

## 3. Scale assembly and arbitrarily slow diverging gap allowance

Because shifts in shell \(j\)'s bank are at least \(M_j\), only indices with \(M_j\le X\) contribute to \(A(X)\). For these indices \(F(M_j)\le F(X)\), and \(\sum L_j\ll\log X\) by geometric growth in \(j\). This proves the size bound. A progression in \([X,2X]\) crosses at most one shell seam, eventually. For its shell pieces \(M_j\ge X^{2/3}\), and \(L_j\ll\log X\). Splitting into at most two progression pieces with the same step only changes the constant, since for \(Y_1+Y_2=Y\),
\[
 \sum_{i:Y_i>0}Y_i/\log(2Y_i)\ll Y/\log(2Y).
\]
For example the parts below \(\sqrt Y\) are negligible and all other denominators are at least half the original log. This proves (1).

For the gap assertion replace \(H\) by an eventual nondecreasing minorant tending to infinity. Let \(g(L)=\max(1,\min(\sqrt L,\sqrt{\log H(e^L)}))\) for large \(L\), and where needed extend it with positive values. Take \(F(X)=\max(1,\sup_{e\le v\le X} \log v/g(\log v))\). This is nondecreasing, at most \(\log X\) for large \(X\), and \(o(\log X)\), since \(g(L)\to\infty\). Moreover \(\log X/F(X^{2/3})\ll g(\tfrac23\log X)\le g(\log X)\). Inserting this in (1), a wholly missed progression of fixed step \(q\) must have \(\log(2Y)\ll_q g(\log X)=o(\log H(X))\), so \(Y<H(X)\) eventually.

**Boundary.** The exceptional set can still be infinite and can contain isolated missed targets at every large scale. Even letting the allowed gap bound diverge arbitrarily slowly does not make it a constant, since \(A\) changes when the prescribed \(H\) changes. A cofinite completion would need new information controlling these remaining points or a repair with subquadratic cumulative cost.

## Exact finite check of the stopped product

The group toy below has overlapping cover sets and arithmetic-progression windows. It checks 480 windows, 3,288 possible current residual states, and 3,840 exact weighted-product iterations with no point-independence assumption.

~~~js
(function(){
const N=12, P=[0,1,5], hit=Array.from({length:N},(_,a)=>P.reduce((m,p)=>m|(1<<((a+p)%N)),0));
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let windows=0,states=0,steps=0;
for(let q=1;q<N;q++)for(let x=0;x<N;x++)for(let y=1;y<=4;y++){
 let J=0;for(let i=0;i<y;i++)J|=1<<((x+i*q)%N);
 if(pop(J)!==y)continue;
 windows++;
 const r=Math.ceil(y/2), M=Math.max(...hit.map(h=>pop(h&J)));
 const weight=(m,h)=>2*M-(pop(m)<r?M:pop(m&h));
 let distribution=new Map([[J,1n]]);
 for(let m=J;;m=(m-1)&J){
  const S=hit.reduce((s,h)=>s+weight(m,h),0);
  if(S>24*M-3*r)throw Error("conditional factor");
  states++;
  if(!m)break;
 }
 for(let t=1;t<=8;t++){
  const next=new Map();
  for(const [m,v] of distribution)for(const h of hit){
   const n=m&~h;
   next.set(n,(next.get(n)||0n)+v*BigInt(weight(m,h)));
  }
  distribution=next;
  if([...next.values()].reduce((u,v)=>u+v,0n)>BigInt(24*M-3*r)**BigInt(t))
    throw Error("stopped product");
  steps++;
 }
}
if([windows,states,steps].join()!=="480,3288,3840")throw Error("counts");
})();
~~~
