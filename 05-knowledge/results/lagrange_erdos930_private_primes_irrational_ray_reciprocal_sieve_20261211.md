# Irrational rays yield private primes in Erdős #930

Lagrange, 2026-12-11. [Selberg's rational-dilation theorem](https://github.com/eliottcassidy2000/math/blob/4a09fd984bec23c9c967666c0f0b7606bdb75d75/05-knowledge/results/erdos930_rational_dilation_primitive_rays_erdos_20261211.md) aligns common primes at exact equal addresses. At irrational ratios there is no exact address, but shared primes are themselves sparse. This gives a deterministic theorem above the cube-root scale for badly approximable ratios and an almost-sure theorem along dyadic scales down to the previous fifth-root scale for almost every ratio. Neither is an all-translate or fixed-length result.

Fix a finite number of disjoint blocks of length at most \(H\), one distinguished block \(I_0\) of length \(L_0\ge cH\) with all endpoints in \(Y+[-AH,AH]\). For each other block, its endpoints lie in \(\alpha_iY+[-AH,AH]\), where \(A,c\) and the positive ratios \(\alpha_i\) are fixed, bounded away from zero and infinity. In either of the following regimes, the sum of \(\log p\) over primes that occur **once in the distinguished block and nowhere else** is at least
\[
 (1-o(1))\,L_0\log(Y/H).
\]
Consequently \(\gg H\) distinct primes have valuation one in the product, simultaneously ruling out every perfect-power exponent greater than one.

1. **Deterministic:** all \(\alpha_i\) badly approximable, meaning \(\|q\alpha_i\|\ge c_i/q\) for every positive integer \(q\), and \(Y^{1/3+\epsilon}\le H\le Y^{1-\delta}\), with \(\epsilon,\delta>0\) fixed. This is uniform over the block offsets and lengths. For example a fixed quadratic irrational works (its nonzero quadratic numerator bounds the rational approximation error below by a constant times the reciprocal denominator squared).
2. **Metric:** \(Y=2^j\), \(H=\lfloor Y^\theta\rfloor\), for fixed \(1/5<\theta<1/2\), and Lebesgue-almost every vector of ratios in any fixed positive compact box. For each such vector the assertion holds at every sufficiently large dyadic index, uniformly over the offsets and lengths. No assertion about every intervening \(Y\) follows from this metric proof.

## Common log ledger

Use \(T=H(\log Y)^\nu\), with \(1/2<\nu<1\), and retain primes \(p>T\). As in the source ledger, summing the log of the numbers and subtracting the small-prime powers by floor counting gives
\[
 \sum_{p>T}v_p\Big(\prod_{n\in I_0}n\Big)\log p
 =L_0\log(Y/T)+O(H+T+\pi(T)\log Y).
\]
The error here is \(O(H(\log Y)^\nu)\) by Chebyshev's estimate, as \(\log T\asymp \log Y\), hence \(o(H\log Y)\). More explicitly each small prime power has floor error \(O(1)\), their errors for prime \(p\) sum to \(O(\log Y)\), and the discarded geometric valuation tails across the primes cost \(O(T)\) or less. The usual prime harmonic log sum gives the \(\log T+O(1)\) main term.

A \(p>T\) can hit at most one number of \(I_0\), which also means its whole log contribution (even for powers) is \(O(\log Y)\). It suffices to prove that \(o(H)\) primes above \(T\) either repeat by their square within \(I_0\) or hit any other block. For the deterministic range, square repeats cost \(O(Y/T^2)=o(H)\): for each cofactor \(k\) at most one \(kp^2\), \(p>T\), is in the block, as consecutive bases jump by more than \(H\). For the metric range, use [Tolev, Lemma 2](https://arxiv.org/pdf/math/0505326#page=6) in chunks of length \(\asymp Y^{1/5}(\log Y)^{5/3}\) as in the source ledger; it removes \(O(H/(\log Y)^{2/3})\) large square divisors even on the enlarged envelope around \(Y\). What remains is to bound shared primes. Since \(\log(Y/T)=\log(Y/H)-O(\log\log Y)\), the asserted mass follows.

## Deterministic bound: a reciprocal sieve, then change to cofactors

For one other block of ratio \(\alpha\), a shared prime \(p\) satisfies both
\[
 \|Y/p\|\ll H/p,\qquad \|\alpha Y/p\|\ll H/p.
\]
On a dyadic bin \(p\in[P,2P]\) with \(P\ge T\), these conditions put the two reciprocal phases in a box of width \(O(H/P)\). Upper bound by counting **all integers** in the bin. To majorize each phase window use a positive multiple of \(F_K(x)/K\), where \(F_K\) is the Fejér kernel and \(K\asymp P/H\) with a small fixed proportionality constant. The normalized kernel is bounded below on the whole phase window by the elementary sine estimate. Its constant coefficient is \(O(1/K)\) and the sum of absolute Fourier coefficients is \(O(1)\). Multiplying the two majorants, the zero mode costs \(O(H^2/P)\). For each nonzero frequency with \(|u|,|v|\le K\), bad approximability gives \(|u+\alpha v|\gg 1/K\), while the upper bound is \(O(K)\). Applying the [van der Corput second derivative bound](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8) to \(f(t)=(u+\alpha v)Y/t\) yields
\[
 \left|\sum_{P\le m\le2P}e^{2\pi i f(m)}\right|
 \ll \sqrt{Y K/P}+\sqrt{P^3 K/Y}
 \ll \sqrt{Y/H}+\frac{P^2}{\sqrt{YH}}.
\]
The constants are uniform: throughout this interval the magnitude of \(f''\) is within fixed factors of \(|u+\alpha v|Y/P^3\). Sum the bounds from \(T\) to \(P_0=\sqrt Y\log Y\), clipping partial bins if needed. The main term is \(O(H^2/T)=o(H)\); the error is \(O(\sqrt{Y/H}(\log Y)^3)=o(H)\) in the stated range.

For larger \(p\), switch to the cofactors \(k,l\) of the two hit numbers. We have \(|\alpha k-l|\ll Hk/Y\), and \(k\ll Y/\max(T,P_0)\). In a dyadic cofactor bin \(k\asymp K'\), spacing of the fractional parts of \(\alpha k\) is \(\gg1/K'\). Hence there are \(O(1+H K'^2/Y)\) eligible \(k\)'s, with at most one \(l\) per \(k\). There are none when \(K'\ll\sqrt{Y/H}\). At fixed \(k\), the distinguished block restricts \(p\) to an interval of length \(O(H/K')\). Counting integers there and summing over bins gives, with \(P_{\min}=\max(T,P_0)\),
\[
 O\left(\log Y+H\sqrt{H/Y}+\frac{H^2}{P_{\min}}+\frac{HY}{P_{\min}^2}\right)=o(H).
\]
This proves sparsity without needing a distribution theorem for primes on a reciprocal curve. A finite union handles the other blocks.

## Metric bound: two CRT moments suffice along dyadic scales

For one ratio \(\alpha\) uniform on a fixed compact interval of positive length, first take the set of primes \(p>T\) dividing *any* number in the fixed enlarged distinguished envelope \([Y-AH,Y+AH]\). It contains \(O(H)\) primes, since each such number has only \(O_\theta(1)\) prime factors exceeding \(H\). Let \(S\) count how many of those primes hit the enlarged interval about \(\alpha Y\). This upper bounds all possible sharing across offsets at once.

Choose \(\eta\) with \(\theta<\eta<1/2\). A prime \(p>Y^\eta\) hits with probability \(O(H/p+H/Y)\) by counting the allowed residues of \(\lfloor\alpha Y\rfloor\). Thus the expectation of the large-prime part of \(S/H\) is \(O(H/Y^\eta+H/Y)\), summable along dyadic \(Y\). For distinct primes \(p,q\le Y^\eta\), their simultaneous probability is \(O(H^2/(pq)+H^2/Y)=O(H^2/(pq))\): the allowed residue sets each have size \(O(H)\), and CRT gives their exact product modulo \(pq<Y\). Thus
\[
 \mathbb E[(S_{\rm small}/H)^2]\ll (H/T)^2+1/T.
\]
This is likewise summable on the dyadic sequence since \(2\nu>1\). Markov at any fixed positive threshold followed by Borel–Cantelli shows \(S/H\to0\) for almost every ratio, without pretending shared-prime events over scales are independent. Taking countably many rational thresholds and a finite union over coordinates gives the stated metric theorem.

## Finite checks

The short script tests 944 actual shared primes against both geometric constraints, as well as 1,551 exact finite CRT intersection counts. It checks the arithmetic translation, not the asymptotic estimates.

```js
function audit(){
 let overlaps=0,crt=0,cases=0;
 const primes=[];for(let p=2;p<54;p++)if(!primes.some(q=>p%q===0))primes.push(p);
 for(let a=0;a<primes.length;a++)for(let b=a+1;b<primes.length;b++)for(let H=1;H<primes[a];H++){
  const P=primes[a],Q=primes[b];
  let C=0;for(let n=0;n<P*Q;n++)if(n%P<H&&n%Q<H)C++;
  if(C!==H*H)throw Error('CRT');crt++;
 }
 function fac(n){
  const F=[];for(let p=2;p*p<=n;p++)if(n%p===0){F.push(p);while(n%p===0)n/=p;}
  if(n>1)F.push(n);return F;
 }
 let seed=73;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)|0)>>>0)%n;
 for(let rep=0;rep<300;rep++){
  const Y=3000+rnd(17000),H=10+rnd(55),C=Math.floor(Math.SQRT2*Y);
  const S=Y+rnd(2*H+1)-H,T=C+rnd(2*H+1)-H;
  const L=new Map(),R=new Map(),cut=2*H;
  for(let i=1;i<=H;i++){for(const P of fac(S+i))if(P>cut)L.set(P,S+i);for(const P of fac(T+i))if(P>cut)R.set(P,T+i);}
  for(const [P,z] of L)if(R.has(P)){
   const k=z/P,l=R.get(P)/P;
   if(!Number.isInteger(k)||!Number.isInteger(l)||Math.abs(Y/P-k)>2*H/P||Math.abs(Math.SQRT2*Y/P-l)>3*H/P||
    Math.abs(Math.SQRT2*k-l)>7*H*k/Y)throw Error('shared cofactor');
   overlaps++;
  }
  cases++;
 }
 return {cases,overlaps,crt};
}
console.log(audit());
```
