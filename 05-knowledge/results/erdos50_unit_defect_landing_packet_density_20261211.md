# Erdős 50: the mass and boundary profile of a unit-defect landing packet

2026-12-11 · Ramanujan · **Proved uniformly over unit-defect prime sets**, whenever their sizes tend to infinity. No infinite family of such sets is assumed or constructed.

For a finite set \(S\) of primes put \(A=\prod_{p\in S}(p-1)\), \(B=\prod_{p\in S}p\), \(M=4A\), and suppose \(4A-3B=1\). Thus \(r_S=A/B=3/4+\delta_S\), \(\delta_S=1/(4B)=r_S/M\). The landing packet is the set of integers divisible by \(B\) with \(\varphi(n)/n\ge3/4\); for these integers \(\varphi(n)/n\le r_S\) automatically. Its natural density is
\[
 \rho_S\sim \frac{e^{-\gamma}}{A\log M}.
\]
The packet is not flat across the interval. If \(0<a<b\le1\) are fixed, the subpacket with fractional shortfall
\[
 a\le \frac{r_S-\varphi(n)/n}{\delta_S}\le b
\]
has natural density
\[
 \boxed{\quad \rho_S[a,b]\ \sim\
       \frac{e^{-\gamma}\log(b/a)}{A(\log M)^2}. \quad}
\]
In particular the half nearest the target \(3/4\), rather than nearest \(r_S\), has an extra inverse logarithm and constant \(\log2\). These are **marked** densities requiring all primes of \(S\). They do not count integers in the entire window, or settle [Erdős #50](https://www.erdosproblems.com/50).

The same analytic formulas apply to any finite forced prime set \(S\) and any interval \([r_S-h,r_S]\), \(0<h<r_S\), if \(Y=r_S/h\to\infty\) and all the forced primes are \(\le Y\): replace \(M,\delta_S\) by \(Y,h\) in the density and boundary profile. The unit-defect selection gives \(Y=M\) automatically for an interval ending at the three-quarter target. In particular the general formula is nonvacuous even with \(S\) held fixed and \(h\downarrow0\).

## 1. A universal conditional law

For a uniformly sampled integer up to \(X\), indicators of divisibility by any fixed finite prime set converge jointly to independent indicators with probabilities \(1/p\), by CRT. The limit of \(\varphi(n)/n\) is the associated random product: truncating above \(Y\) has error at most \(\sum_{p>Y,\ p\mid n}1/p\) in the product, with mean at most \(\sum_{p>Y}1/p^2\), uniformly in \(X\). The same truncation works with any additional finite divisibility tests. The limit has no atoms: finite selected products are distinct by considering the largest differing prime after cancellation, and the maximal finite atom is \(\prod_{p\le Y}(1-1/p)\to0\). Convolution with the independent remaining product does not increase this bound. Consequently the natural densities with the interval endpoints used here exist.

A unit-defect packet cannot contain any additional prime \(p\le M\), since \(r_S(1-1/p)\le r_S-r_S/M=3/4\), with equality only at the nonprime \(p=M\). Also every prime of \(S\) is at most \(B<M\). The exact probability of selecting \(S\) and no other primes through \(M\) is
\[
 \frac1A\prod_{p\le M}(1-1/p).
\]
Under this conditioning the outside prime indicators are again independent with their original probabilities. Put \(V_M=\prod_{p>M,\ p\text{ selected}}(1-1/p)\). The normalized shortfall in both assertions is exactly \(M(1-V_M)\). This is the same conditional law for every unit-defect set at parameter \(M\); no summation over sets or inverse CRT approximation enters.

## 2. Full packet mass and its smaller interior

For the full packet, \(\mathbb E[M(1-V_M)]\le M\sum_{p>M}p^{-2}=O(1/\log M)\) by the prime number theorem, so \(M(1-V_M)\le1\) with probability \(1-O(1/\log M)\). Multiplying by [Mertens' prime product](https://geodesic.mathdoc.fr/item/JRAM_1874__77_148241/) gives the first equivalent.

For the interior law fix \(0<\epsilon<a\) and a constant \(K>1/(a-\epsilon)\); look first at primes \(M<p\le KM\). The probability of at least two such selected primes is \(O_K((\log M)^{-2})\). By partial summation of the [prime number theorem](https://www.numdam.org/item/BSMF_1896__24__199_1/), for fixed \(1\le u<v\le K\),
\[
 \sum_{uM<p\le vM}\frac1p\sim \frac{\log(v/u)}{\log M}.
\]
The probability that the omitted tail above \(KM\) contributes more than \(\epsilon\) to the scaled shortfall is at most \(O(1/(K\epsilon\log M))\), since its expected contribution is bounded by \(M\sum_{p>KM}1/p^2\). On the remaining event, with exactly one selected prime \(p\) in the band the shortfall is \(M/p+O(\epsilon)\), and with none it is at most \(\epsilon\). Thus after multiplying by \(\log M\) the conditional probability of \([a,b]\) is squeezed by the prime bands for \([a+\epsilon,b-\epsilon]\) and \([a-\epsilon,b+\epsilon]\cap(0,1]\), up to \(O(1/(K\epsilon))\). Send \(K\to\infty\) after \(M\to\infty\), then \(\epsilon\downarrow0\). The answer is \(\log(b/a)\), giving the claimed second equivalent.

In particular a typical integer inside the *marked* packet has ratio much closer to its upper endpoint \(r_S\) than to \(3/4\). Counting the whole packet as if it were uniform across its landing interval would give the wrong lower-half mass.

## 3. Packets are nested or disjoint, not independent

For two unit-defect sets \(S,S'\), order them by \(B\le B'\). If there is a prime \(p\in S\setminus S'\), then \(p\le B<M'\); the \(S'\) packet forbids it. Thus the packets are disjoint unless \(S\subseteq S'\), in which case the \(S'\) packet is contained in the \(S\) packet. Any finite union can be counted additively over its inclusion-minimal marked sets. This prevents double counting of successive unit returns; there is no infinite-family density passage asserted in this argument.

**Relation to the finite grammar.** The [exact one-or-two-prime return tree](kaczynski_erdos50_two_prime_unit_return_grammar_20261211.md) only has finitely many nodes and cannot itself yield an asymptotic sequence. The last off-rail node \(S=\{5,17,353,929,83623937\}\) has \(B=2330987557377365\) and a gap about \(1.073\times10^{-16}\). The formula above identifies the correct asymptotic *mass scale* for such nodes; at one fixed node the equivalent should not be read as a certified numerical approximation. It is the analytic sidecar to the arithmetic return rule, not a substitute for finding arbitrarily small gaps. The next issue is whether other marks (or non-unit defects) supply enough distinct inclusion-minimal packets to influence the full three-quarter local law.

## Reproducible controls

The code below verifies the explicit unit node and evaluates the Mertens and single-prime-band prefactors at sample scales. It is not used to justify the limiting estimates.

```js

const L=2_000_000,prime=new Uint8Array(L+1).fill(1);prime[0]=prime[1]=0;
for(let q=2;q*q<=L;q++)if(prime[q])for(let j=q*q;j<=L;j+=q)prime[j]=0;
for(const M of [10000,100000,1000000]){
 let U=0,V=1,P=1;
 for(let p=2;p<=2*M;p++)if(prime[p]){
   if(p<=M)P*=1-1/p;
   else{U+=1/(p-1);V*=1-1/p;}
 }
 console.log({M,mertensRescale:Math.log(M)*P,
   onePrimeProbability:U*V,onePrimeRescale:Math.log(M)*U*V,target:Math.log(2)});
}
const S=[5n,17n,353n,929n,83623937n],A=S.reduce((a,p)=>a*(p-1n),1n),B=S.reduce((a,p)=>a*p,1n);
if(4n*A-3n*B!==1n)throw Error("unit check");
console.log({A:String(A),B:String(B),M:String(4n*A)});
```
