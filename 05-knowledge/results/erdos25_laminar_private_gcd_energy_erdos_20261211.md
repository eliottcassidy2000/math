# Erdős #25: A summable gcd-overlap budget replaces private CRT independence

**PROVED, arbitrary phases under a laminar-core condition.** In the [reused-coordinate stopping theorem](erdos25_laminar_reused_crt_tokens_erdos_20261211.md), the distinct private coordinates were pairwise coprime. They may instead overlap, including in families with no finite partition into coprime lanes, if their off-diagonal gcd overlap is summable. A prime-product construction gives examples of this kind with unbounded squarefree rank, divergent reciprocal weight, and no representation by the [sparse-core logarithmic-moment theorem](erdos25_sparse_core_repertoire_log_moment_erdos_20261211.md). This is a restricted result for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a resolution.

## Conditional second moment and the density theorem

Let the physical rows have moduli \(m_i=d_i q_i\), one residue \(a_i\bmod m_i\), and finite thresholds \(T_i\ge m_i\). Every private modulus \(q_i\) is coprime to every core modulus \(d_j\), while different private moduli can share factors with one another. Suppose the core cylinders \(a_i\bmod d_i\) are laminar. Distinct values of the private modulus index coordinates below; repeated appearances of one value are pooled.

For a fixed core point \(x\), let \(F_q(x)\) be the set of forbidden residues modulo \(q\) present at \(x\), and set \(s_q(x)=|F_q(x)|/q\). On the private profinite factor write \(Y_q=1_{\{y\bmod q\in F_q(x)\}}\). Among two residue lists a compatible pair modulo \(g=\gcd(q,q')\) has simultaneous measure \(g/(q q')\), while an incompatible pair has measure zero. Therefore
\[
 \operatorname{Cov}(Y_q,Y_{q'})\le(\gcd(q,q')-1)s_q(x)s_{q'}(x).
\]
For a finite coordinate list define \(R=\sum_q s_q(x)\) and let \(E\) be the sum of the displayed upper bounds over ordered distinct coordinates. Then
\[
   \Pr(\text{no private hit}\mid x)\le \frac{R+E}{R^2}
   \qquad (R>0).
\]
It follows that on the set \(\sum_qs_q(x)=\infty\), coverage is conditionally full if along increasing finite prefixes \(E=o(R^2)\) on a subsequence. In particular this holds if the positive overlap series converges there. For a phase-independent sufficient condition one may bound \(|F_q(x)|\le B_q\) uniformly and require
\[
  \sum_{q\ne q'}\frac{(\gcd(q,q')-1)B_q B_{q'}}{q q'}<\infty.
  \tag{1}
\]

Under this divergence-to-full-coverage condition, the activated union has natural density equal to its actual profinite Haar width. The numerical product formula must not be used for overlapping \(q\)'s. Here is exactly where the stopping proof changes. The safe-label compression and the delayed stop count depend only on the core laminarity, not on relations between different private moduli. After discarding a finite list \(J\) of private moduli, stop a core branch when its ancestral distinct-label charge \(\sum 1/q\) exceeds \(\eta\). The safe representative rows have total reciprocal-modulus sum at most \(\eta\). The stop cylinders are disjoint, and their delayed union has density equal to their Haar width after intersecting any fixed periodic guard. For larger and larger \(J\), their full cylinder union decreases to the conditional divergence set. The second moment above, instead of a CRT product, now proves that this limiting set is covered Haar-almost surely. A finite original Haar guard of width within \(\varepsilon\) of the full union therefore leaves at most \(\varepsilon+o_J(1)\) stopped mass. Finite coordinate lists are themselves approximable by finite original rows by compression of each label to disjoint maximal cylinders. Taking the safe budget and guard error to zero proves the upper natural-density bound; the lower bound follows from finite prefixes.

## Unbounded-rank private moduli with finite overlap

We construct distinct squarefree tags \(q\), with one mark per tag, whose reciprocal sum diverges but whose overlap (1) for \(B_q=1\) is finite. The construction has no sparse-core explanation, even after discarding a reciprocal-summable subfamily.

At block \(j\), fix rank \(k_j\ge2\) tending to infinity. Choose \(h_j\) so large that \(e^{k_j/h_j}-1\le 2^{-j-4}\). Let \(Y_j\) exceed every previously used prime, with \(\log Y_j\ge h_j+1\) and \((h_j+1)Y_j^{-(k_j-1)}\le2^{-j}\); increase it also so \(4Y_j^{-k_j}\le1/8\). Using divergence of prime reciprocals, choose \(k_j\) disjoint finite pools of primes, each above \(Y_j\), with reciprocal sums \(h_i\in[h_j,h_j+1]\). A candidate tag is the product of one prime from each pool. The total reciprocal weight of all candidates is \(W=\prod_i h_i\).

Keep each candidate independently with probability \(1/W\). The retained weight \(Z\) has mean 1, variance at most \(Y_j^{-k_j}\), and hence lies in \([1/2,3/2]\) with probability at least \(7/8\). For the expected overlap of distinct retained tags, it is safe to add the diagonal *before* multiplying by \(W^{-2}\). The full ordered pair sum factors exactly:
\[
 \frac{1}{W^2}\sum_{q,q'\text{ candidates}}
       \frac{\gcd(q,q')-1}{q q'}
 =\prod_i\left(1+\frac{\sum_{p\in P_i}(p-1)/p^2}{h_i^2}\right)-1
 \le e^{k_j/h_j}-1.
\]
This records the extra contribution only when the two candidates choose the same prime in a given pool. By Markov there exists a retained block of weight at least \(1/2\) (and at most \(3/2\)) with overlap at most \(2^{-j}\). Pick one such finite block at each stage. Distinct blocks use disjoint primes, so no overlap is charged across blocks.

The resulting family is not reduced to the pairwise-coprime case by finite partition or deleting summably many tags. Any pairwise-coprime subfamily uses each first-pool prime at most once in block \(j\), and the other \(k_j-1\) prime reciprocals are each at most \(1/Y_j\). Its weight in the block is thus at most \((h_j+1)/Y_j^{k_j-1}\le2^{-j}\). Any finite union of these subfamilies has finite reciprocal weight.

It is also outside every fixed-rank sparse-core repertoire of the stated type. Suppose \(q=d v\) with \(d\in\mathcal D\) and \(v\) having at most \(r\) exponent-one prime factors. In a sufficiently late block \(k_j>r\), so \(d>1\), and squarefreeness means \(v\) chooses at most \(r\) remaining pool primes. The entire reciprocal weight of candidate tags containing this \(d\) is at most \((h_j+1)^r/d\). Since \(\log(2d)\ge\log Y_j\ge h_j+1\), covering the block's retained weight forces
\[
   \sum_{\substack{d\in\mathcal D\\ d>1,\ d\mid q\ {\rm for\ some\ tag\ in\ block}\ j}}
        \frac{(\log(2d))^r}{d}\ \ge\ Z_j\ \ge\ 1/2.
\]
Distinct blocks have no common eligible \(d>1\). Even after omitting a subfamily of finite reciprocal weight, the same argument applies with retained block weights whose sum diverges. Thus no such repertoire has a finite reciprocal log moment.

With no core, the constructed bank has density one for **every** choice of residues and arbitrary finite activation delays. Reserving a separate prime \(\ell\) and using the same tags on the sole core cylinder \(0\bmod\ell\) instead gives exactly \(1/\ell\). One can in addition reuse each private tag on a deeper cylinder with another mark; a uniform two-mark cap preserves (1).

## Exact replay

Test the conditional variance inequality against literal congruence counts for correlated residue lists, and the exact pair-product identity on three small pool systems. The infinite block construction is an existence proof, not an extrapolation from the finite tests.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let state=17;
const rnd=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>7)%n;};
let covariances=0,points=0,products=0;
for(const Q of [[6,10,15],[4,6,9,10],[6,14,21,35],[5,9,11,15]]){
 const P=Q.reduce((a,b)=>a*b/gcd(a,b),1);
 for(let t=0;t<120;t++){
  const F=Q.map(q=>new Set(Array.from({length:q},(_,i)=>i).filter(()=>rnd(3)===0)));
  const S=Q.map((q,i)=>F[i].size*(P/q));
  let a=0,b=0;
  for(let n=0;n<P;n++){
   const J=Q.reduce((s,q,i)=>s+Number(F[i].has(n%q)),0);
   a+=J;b+=J*J;points++;
  }
  const A=S.reduce((i,j)=>i+j,0),B=S.reduce((r,u,i)=>r+S.reduce((j,v,k)=>j+(i===k?0:(gcd(Q[i],Q[k])-1)*u*v),0),0);
  if(a!==A||P*b-A*A>P*A+B)throw Error("covariance");
  covariances++;
 }
}
for(const pools of [[[2,3],[5,7,11]],[[2,3,5],[7,11],[13,17,19]],[[3,7],[11,13],[17,31],[23,29]]]){
 const P=pools.flat().reduce((a,p)=>a*BigInt(p),1n);
 const F=pools.reduce((L,V)=>L.flatMap(a=>V.map(p=>a*p)),[1]);
 const W=F.reduce((a,q)=>a+P/BigInt(q),0n);
 let E=0n;
 for(const q of F)for(const z of F)E+=BigInt(gcd(q,z)-1)*(P/BigInt(q))*(P/BigInt(z));
 const factors=pools.map(V=>{
  const d=V.reduce((a,p)=>a*BigInt(p),1n),h=V.reduce((a,p)=>a+d/BigInt(p),0n);
  const e=V.reduce((a,p)=>a+BigInt(p-1)*(d/BigInt(p))**2n,0n);
  return h*h+e;
 });
 if(E+W*W!==factors.reduce((a,b)=>a*b,1n))throw Error("block product");
 products++;
}
console.log({covariances,points,products});
```

Output: `covariances=480, points=109800, products=3`.
