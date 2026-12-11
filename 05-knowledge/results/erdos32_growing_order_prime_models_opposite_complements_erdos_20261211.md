# Growing-order prime models with opposite complement scales

**PROVED, model separation; [Erdős #32](https://conjectures.io/problems/erdos32-erdos-32) itself remains OPEN.** For each fixed \(0<\eta<1\), there are two random integer sets with the same prime number theorem in every fixed arithmetic progression. Their inclusion indicators have *exactly the same joint law* on every set of at most
\[
  (1-o(1))\frac{\log X}{(\log\log X)^{1+\eta}}
\]
distinct integers, all \(\ge X\). Nevertheless, the independent model almost surely needs \((1-o(1))\log^2 X\) shifts in any cofinite additive complement, whereas the other model has one deterministic complement of size \(O_\eta(\log^2 X/(\log\log X)^\eta)\). Alternatively, for any fixed \(0<\gamma<1\) one can match to order \(\lfloor(\log X)^{\gamma/2}/2\rfloor\) and get a complement of size \(O_\gamma(\log^{1+\gamma}X)\). The one-point predecessor is [here](erdos32_matched_marginal_prime_models_opposite_complement_scales_erdos_20261211.md).

## 1. Erase the empty atom without changing the first k moments

Let \(m\ge2\), \(p=1/m\), \(\ell=k+1\), and \(n\ge m\ell\). In a block of \(n\) permitted sites let the count have modified probabilities
\[
 b'_s=b_s-b_0(-1)^s\binom{\ell}{s},\quad
 b_s=\binom ns p^s(1-p)^{n-s}\qquad (0\le s\le n)
\]
with the binomial coefficient zero for \(s>\ell\). Thus \(b'_0=0\). The only subtractions for \(s>0\) satisfy
\[
  b_s/b_0=\frac1{s!}\prod_{i=0}^{s-1}\frac{n-i}{m-1}
   \ge \frac1{s!}\prod_{i=0}^{s-1}(\ell-i)=\binom{\ell}{s}
   \qquad (s\le\ell).
\]
The \(\ell\)-th finite difference annihilates every polynomial of lower degree, including the constant, so this is a probability law with the original factorial moments of orders \(0,\ldots,k\). Given the count, sample a uniform subset of that size. For \(t\le k\), the probability that \(t\) specified sites are all selected is \(\mathbb E\binom{S}{t}/\binom nt=p^t\); inclusion–exclusion gives the full product law on those sites. At \(t=\ell\) the all-selected probability changes by \(-(-1)^\ell b_0/\binom n\ell\), so this is not full independence.

The *whole block configuration* differs in total variation by exactly \(2^{\ell-1}b_0 \le \tfrac12 e^{-(1-\log 2)\ell}\) from the independent block, since conditional on count the laws agree. On a deterministic collection of blocks the TV is at most the sum of these errors. Thus a single block is very close even as the empty atom changes from strictly positive to impossible. This is an explicit nonempty-law use of the finite moment framework for bounded independence (compare [Peled–Yadin–Yehudayoff](https://arxiv.org/abs/0801.0059), which studies maximizing the opposite, all-ones event after complementation).

## 2. Prime-wheel model

Write \(L_j=\exp(\sqrt j)\), \(X_j=\lfloor\exp L_j\rfloor\), and \(I_j=[X_j,X_{j+1})\). Choose
\[
 Q_j=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\log(j+2)}\rfloor),\quad
 \rho_j=\varphi(Q_j)/Q_j,\quad
 m_j\equiv1\bmod Q_j,\qquad m_j=\rho_j L_j+O(Q_j).
\]
Ignore finitely many initial sites so that \(m_j\ge2\) and \(k_j\ge2\). Permitted sites have \((a,Q_j)=1\) and individual inclusion probability \(1/m_j\); others are always absent. In the independent model choose them independently. In the second model partition each shell into consecutive blocks of base length
\[
 H_j=Q_j\left\lceil\frac{m_j(k_j+1)}{\varphi(Q_j)}\right\rceil.
\]
Merge any terminal remainder into the last full block. All lengths lie in \([H_j,2H_j)\); each block contains at least \(m_j(k_j+1)\) permitted sites because its first \(H_j\) integers are complete wheel periods. Crucially the finite-difference construction uses *one cell per block*, not one cell per reduced residue; there is no extra wheel factor in the block length. Apply §1 independently to these permitted cells. With \(k_j\) increasing, across all sites from shell \(j\) onwards the two models have the same law on every tuple of at most \(k_j\) distinct sites. The choices below make \(H_j=O(L_j(k_j+1))\), very small compared to shell length.

For any fixed modulus \(d\), eventually \(d\mid Q_j\). In any reduced class, an interval of length \(v\) in this shell contains \(v\rho_j/\varphi(d)+O(Q_j)\) permitted sites. One has \(Q_j\le \lfloor\sqrt{\log(j+2)}\rfloor!\), \(\rho_j\ge 1/Q_j\), and \(L_{j+1}/L_j\to1\). Summing the mean counts over shells gives \((1+o(1))\operatorname{Li}(X)/\varphi(d)\); individual errors sum to at most \((\log\log X)^{2+o(1)}\). Nonreduced classes have only finitely many points. Both models have pairwise independent indicators, so count variance is at most the mean. Chebyshev on \(X=u^2\), Borel–Cantelli for countably many error tolerances and classes, and monotonicity between checkpoints give the fixed-modulus PNT almost surely.

The [independent-model lower bound](erdos32_matched_marginal_prime_models_opposite_complement_scales_erdos_20261211.md#every-small-bank-leaves-many-holes-in-the-independent-model) applies with this mesh: the bound uses uniformly averaged hazard on translates of \([N/2,N]\), an \(O(Q_j)\) per-endpoint error and \(\rho_j[-\log(1-1/m_j)]\sim1/\log a\) uniformly within each shell. Here the number of shells up to \(N\) is \(O((\log\log N)^2)\), so the sum of those endpoint errors is still \(o(N/\log N)\). The same Jensen and read-\(k\) bound yields polynomially many holes simultaneously for every adaptive shift bank smaller than \((1-\epsilon)\log^2N\), for every fixed \(\epsilon>0\) and all sufficiently large dyadic \(N\).

## 3. One deterministic thin complement, even across seams

For each large \(j\), put \(8\max(H_{j-1},H_j)+2\) consecutive shifts starting at \(\lfloor X_{j-1}/2\rfloor\) into \(A\). When \(t\in I_j\), subtracting these shifts gives a consecutive interval in \(I_{j-1}\cup I_j\), since \(X_j/X_{j-1}\to\infty\) and all block lengths are polylogarithmic. One of its two shell pieces has length greater than four times the base block length there. Any such piece contains a whole block, since intersecting only two blocks would give length less than that; every whole block is occupied. Hence every \(t\) sufficiently large belongs to \(A+P\), for *every* allowed selection outcome.

Take \(k_j=\lfloor L_j/(\log L_j)^{1+\eta}\rfloor\) eventually. Then \(H_j=O(L_j^2/j^{(1+\eta)/2})\) and
\[
 \sum_{i\le j} H_i=O\big(L_j^2/j^{\eta/2}\big).
\]
For the sum, terms \(i\le j/2\) are exponentially smaller in \(\sqrt j\), and on the remaining terms \(L_i^2/L_j^2\le \exp[-(j-i)/\sqrt j]\). For \(X\in I_j\), only shift blocks of indices at most \(j+2\) can begin below \(X\), eventually. The resulting bound is \(O(\log^2 X/(\log\log X)^\eta)\), and both the correlation order and the count interpolate because \(L_{j+O(1)}/L_j\to1\). For the second regime set \(k_j=\lfloor L_j^{\gamma/2}\rfloor\); the same sum is \(O(\sqrt j L_j^{1+\gamma/2})=O_\gamma(\log^{1+\gamma}X)\).

**Boundary.** These are sieved integer surrogates, not claims that the primes have the product joint law. The model theorem isolates a missing type of input: uniform control of empty translates, or a structural rule excluding an occupied block mesh, not just increasingly many low-order product identities. Even a whole-block law at exponentially small TV error does not by itself control this extremal covering property.

## Exact replay

The following checks 702 rational count laws, 4,212 matching factorial moments, 702 first mismatches, and 199,000 seam targets in a synthetic mesh.

~~~js
(function(){
const C=(n,s)=>{if(s<0||s>n)return 0n;let z=1n;for(let i=1;i<=s;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
let laws=0,moments=0,next=0,targets=0;
for(let m=2;m<=14;m++)for(let k=1;k<=9;k++)for(let d=0;d<=5;d++){
 const ell=k+1,n=m*ell+d,M=BigInt(m),W=BigInt(m-1)**BigInt(n);
 const a=Array.from({length:n+1},(_,s)=>C(n,s)*BigInt(m-1)**BigInt(n-s)
     -(s%2?-1n:1n)*W*C(ell,s));
 if(a[0]!==0n||a.some(x=>x<0n))throw Error("law"); laws++;
 for(let t=0;t<=ell;t++){
  const got=a.reduce((z,x,s)=>z+C(s,t)*x,0n);
  const want=C(n,t)*M**BigInt(n-t);
  if(t<ell){if(got!==want)throw Error("matched");moments++;}
  else {if(got-want!==(ell%2?W:-W))throw Error("first unmatched");next++;}
 }
}
const X=[100,1000,14000,200000],H=[12,30,60];
function blocks(a,b,h){
 const s=[];while(a+2*h<=b){s.push([a,a+h-1]);a+=h;}
 s.push([a,b-1]);return s;
}
for(let j=1;j<3;j++){
 const s=blocks(X[j-1],X[j],H[j-1]).concat(blocks(X[j],X[j+1],H[j]));
 const a=Math.floor(X[j-1]/2),w=8*Math.max(H[j-1],H[j])+2;
 let i=0;
 for(let n=X[j];n<X[j+1];n++){
   while(i<s.length&&s[i][0]<n-a-w+1)i++;
   if(i===s.length||s[i][1]>n-a)throw Error("seam");
   targets++;
 }
}
if([laws,moments,next,targets].join()!=="702,4212,702,199000")throw Error("counts");
return [laws,moments,next,targets];
})();
~~~
