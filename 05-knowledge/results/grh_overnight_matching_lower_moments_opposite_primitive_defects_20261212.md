# Overnight GRH checkpoint 10: many exact prime moments, then opposite signed defects

**Unconditional, for actual primes and an average over primitive characters and time.** The lower moments can look exactly like independent prime phases, yet the first unresolved even moment can be below or above the complex Gaussian moment, with the sign chosen by the conductor. The exact agreement persists through a growing number of moments. This extends [checkpoint 9's primitive-only second-moment sign](grh_overnight_primitive_prime_window_protected_sign_20261212.md); it is not a fixed-character Type II estimate or a proof of GRH.

Let \(W\ge0\) be the normalized time density of checkpoints 8–9. Its Fourier transform is nonnegative, supported on \([-1,1]\) in the angular convention, and strictly positive near 0. Let \(\mathcal P\) consist of the odd primes in \((Y,2Y]\) coprime to the conductor \(q\), with size \(P\). For \(\chi\) uniform over the primitive characters modulo \(q\), and \(v\) independently distributed with density \(W\), put
\[
 Z=\sum_{p\in\mathcal P}\chi(p)p^{-iTv},\qquad
 Z_{\rm ind}=\sum_{p\in\mathcal P}U_p,
\]
where the \(U_p\) are independent uniform unit-circle variables. The reference complex Gaussian has variance \(\mathbb E|Z_{\rm G}|^2=P\), hence moments \(\mathbb E|Z_{\rm G}|^{2k}=k!P^k\).

## An isolated first collision order

Fix an integer \(K\ge2\). Write \(q_0=q/\operatorname{rad}(q)\), \(g=\operatorname{lcm}(2,q_0)\), \(p_*\) for the smallest prime factor of \(q\), \(B=\varphi^*(q)/\varphi(q_0)\), and \(H=(2Y)^K/T\). Assume there is at least one primitive character, \(T\ge1\), and
\[
 T\log(Y/2^K)>1,\qquad H/(2Y)<g,\qquad H<gp_*.
\]
Then every mixed complex moment of **total degree at most \(2K-1\)** agrees exactly with \(Z_{\rm ind}\). The moment difference at degree \(2K\) is confined to \(\mathbb E|Z|^{2K}\); relative to the independent-phase value it has sign \((-1)^{\omega(q)}\) or is zero. For a constant \(C_W>0\) the magnitude is bounded below by
\[
 \frac{c_W}{B}
 \left[\frac{P^{2K}H}{C_W 4^K Y^K\varphi(q_0)}
       -K!P^K\right]_+ .
\]
In particular, this lower estimate needs no Hardy–Littlewood assumption, no prime distribution in residue classes modulo \(q\), and no information about zeros.

Write \(c_k(m)\) for the number of ordered \(k\)-tuples of primes from \(\mathcal P\) with product \(m\). The expansion of \(Z^k\) weights product \(m\) by \(c_k(m)\chi(m)m^{-iTv}\). Distinct prime factorizations never tie, and each multiplicity is at most \(k!\). Its diagonal
\[
 D_k=\sum_m c_k(m)^2=\mathbb E|Z_{\rm ind}|^{2k}
\]
is exactly the independent-phase moment. In an unbalanced \(Z^j\overline Z^\ell\), \(j+\ell\le2K\), the larger product is at least \(Y^{\max(j,\ell)}\) and the smaller at most \((2Y)^{\min(j,\ell)}\); hence its log-frequency is beyond the time filter's support. For balanced order \(k\le K\), the support forces \(|m-n|\le (2Y)^k/T\), from \(\log(n/m)\ge(n-m)/n\) when \(n>m\). At \(k<K\) the bound is less than \(g\); the exact primitive kernel from checkpoint 9 is zero on such nonzero differences of odd products. At \(k=K\), every contributing distinct pair instead has the same kernel value \((-1)^{\omega(q)}/B\), since \(g\mid m-n\) and \(0<|m-n|<gp_*\). This proves the sign without discarding the signed kernel.

For the lower bound put products in cells according to their reduced residue modulo \(q_0\) and a spatial interval of length \(\delta_W Y^K/T\). Same-cell pair differences are even; the residue and parity give the required \(g\)-divisibility. The length forces \(T|\log(n/m)|\le\delta_W\), where \(\widehat W\ge c_W>0\). There are at most \(C_W 4^K Y^K\varphi(q_0)/H\) cells. Cauchy–Schwarz on weighted cell counts with total weight \(P^K\), followed by subtracting \(D_K\le K!P^K\), proves the bound. The factor \(4^K\) keeps the constants explicit when the tested order grows.

## Both signs in arithmetic families, even beyond the Gaussian baseline

Take \(0<c<1/4\) fixed and \(K=\lfloor c\log Y/\log\log Y\rfloor\) for sufficiently large \(Y\). Set \(H=\sqrt Y\), \(T=(2Y)^K/H\). Pick odd primes \(p_1\in[H,2H]\), \(p_2\in(2H,4H]\) by Bertrand's postulate, and compare \(q_-=p_1\) with \(q_+=p_1p_2\), using the **same prime input and time window**. Both conductors have \(q_0=1\) and \(g=2\), and their factors are below \(Y\). They meet all the conditions. Since \(P\asymp Y/\log Y\) and
\[
 4^K K!(Y/P)^K\le Y^{2c+o(1)}=o(\sqrt Y),
\]
the lower bound is strictly positive on both sides. The negative-conductor moment is below \(D_K\). For the positive conductor \(B=(p_1-2)(p_2-2)\asymp H^2\); its excess over \(D_K\) is at least a constant times \(P^{2K}/(4^K Y^K H)\). But
\[
 0\le K!P^K-D_K\le K!P^K\binom K2/P
\]
by retaining ordered tuples whose primes are all distinct and bounding the probability of a repeated prime by \(\binom K2/P\). The ratio of the positive excess bound to this possible diagonal deficit is \(\gg P/[H\,K^2\,4^K K!(Y/P)^K]\), tending to infinity. Consequently
\[
 \mathbb E|Z_{q_-}|^{2K} < K!P^K < \mathbb E|Z_{q_+}|^{2K},
\]
although all complex moments of lower total degree agree between the two families and the independent phases. The value \(1/4\) is a sufficient range from this occupancy proof, not a proved threshold. Any fixed \(K\ge2\) likewise works eventually.

This is a concrete limitation of inferring the next joint moment from a finite bank of lower ones, even on the true prime input. It comes from collisions of **products** of primes, not from prime powers omitted in a second-moment explicit formula. Exceptional real zeros or conjugate-pair symmetries are not needed: the finite character identity treats every primitive row, including complex characters, but the result averages them. No estimate for the signed error of a *single* row follows. For the next checkpoint, separate this deterministic conductor-sign component from the within-bank variation before trying to transfer any moment to a fixed character.

## Joint Gram interpretation

The matching is stronger than matching moments of just one sum. For the whole prime-phase vector \((\chi(p)p^{-iTv})_{p\in\mathcal P}\), test a monomial with \(j\) unconjugated and \(\ell\) conjugated factors. The same individual product calculation gives exactly the independent torus value for \(j+\ell<2K\). Consequently every homogeneous monomial Gram through degree \(K-1\) is exactly the identity (index once by each prime multiset). At degree \(K\) a colliding pair of distinct monomials with positive time weight gives the \(2\times2\) Gram \(I+\bigl(\begin{smallmatrix}0&\eta\\\eta&0\end{smallmatrix}\bigr)\), with \(\eta=(-1)^{\omega(q)}\widehat W(T\log(n/m))/B\). Its deviation from the independent Gram has eigenvalues \(\pm|\eta|\). Thus the sign theorem for the aligned sum is not a positive-semidefinite ordering of the full Gram, even though the full Gram itself is positive semidefinite. Both the alignment and the choice of comparison matter.

## Finite replay

Four windows on actual small primes check support, moment diagonals, and 565 unordered distinct product pairs certified in the strict positive interior for the triangular Fourier window. The test \(Th<m\) implies \(T\log(1+h/m)<1\) exactly by \(\log(1+x)<x\), with no floating-point comparison to the filter boundary for those witnesses. This is a finite sign witness, not a numerical verification of the growing Gaussian comparison.

```js
function primes(n){const a=[];for(let j=2;j<=n;j++)if(a.every(p=>p*p>j||j%p))a.push(j);return a;}
function product(P,k){let A=new Map([[1,1]]);for(let j=0;j<k;j++){const B=new Map;for(const [a,c] of A)for(const p of P)B.set(a*p,(B.get(a*p)??0)+c);A=B;}return A;}
let exactDiags=0,hits=0;
for(const [Y,K,T,p,r] of [[40,2,100,89,97],[100,2,260,211,223],[200,2,570,409,419],[100,3,67000,211,223]]){
 const A=primes(2*Y).filter(p=>p>Y);
 const datasets=Array.from({length:K+1},(_,k)=>product(A,k));
 if(!(T*Math.log(Y/2**K)>1)||!((2*Y)**(K-1)/T<2)||!((2*Y)**K/T<2*p))throw Error('window');
 let force=0, weightedPairs=0;
 for(let k=1;k<=K;k++){
 const R=[...datasets[k]].sort((a,b)=>a[0]-b[0]);let diagon=0;
 for(let i=0;i<R.length;i++){
  diagon+=R[i][1]**2;
  for(let j=i+1;j<R.length;j++){
   const m=R[i][0],n=R[j][0],h=n-m;
   if(h>(2*Y)**k/T)break;
   if(k<K||h%2||h%p===0||h%r===0)throw Error('protected pair');
   if(T*h<m){force++;weightedPairs+=R[i][1]*R[j][1];}
  }
 }
 if(k===2&&diagon!==2*A.length**2-A.length)throw Error('fourth diagonal');
 exactDiags++;
 }
 if(force===0)throw Error('need exact positive pairs');
 hits+=force;
 console.log({Y,K,T,primes:A.length,force,weightedPairs});
}
console.log({hits,exactDiags});
```

Archive cues: [the two-slot moment dichotomy](https://github.com/eliottcassidy2000/math/commit/867d5ece7a20dc68a15722d2c77bda5fdbc9bf1c) for identifying the order where the moment first detects a difference; [one Mellin function with multiple reads](https://github.com/eliottcassidy2000/math/commit/5a304ee2c6d662e2583c5dfd51f78fdff627f332) for keeping the time window fixed while changing the reading order; [tournament sign rotation](https://github.com/eliottcassidy2000/math/commit/9c359b3b8db4da4a4ba7aa50390c98f0b7cd0e45) for separating the sign choice from a common lower-order read. Those archival analogies are not inputs to the proof.
