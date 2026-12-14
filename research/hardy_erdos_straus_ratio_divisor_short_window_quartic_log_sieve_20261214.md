# A quartic-log Erdős–Straus saving from a ratio of two divisors

**Theorem.** For each fixed (A>0), all but (O_A(X\exp[-c_A(\log\log X)^4])) primes (p\in[X,2X]) admit an Erdős–Straus solution with smallest denominator (x) satisfying (0<4x-p\le(\log X)^A), for some (c_A>0). This extends [Parmenides's cubic-log square-divisor sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/af2235eee01e5fbf07ce89a79aca7661a6dbf23c/abstract-concepts/erdos242-square-divisor-short-window-cubic-log-sieve.md) and [Shannon's localized prime-factor sieve](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f). The new step is to retain a **reduced ratio of two disjoint divisors**, not just a divisor. This is a localized almost-all theorem, not a solution of [Erdős #242](https://www.erdosproblems.com/242) or a comparison to unrestricted exceptional-set bounds.

## Exact witness and disjointness

For (p\equiv1\pmod4), let (m\equiv3\pmod4) be positive and put (x=(p+m)/4). Suppose (s,t\le S), ((s,t)=1), (st\mid x), and (q>S) is a prime dividing (x). If (q\equiv -t/s\pmod m) (with both (s,t) units), then
```
d = x q s/t,          e = x t/(q s)
```
are positive integers with (de=x^2) and (d\equiv e\equiv-x\pmod m). Thus (x,p(x+d)/m,p(x+e)/m) give the required fractions, and (x) is smallest for (p>m). The case (p\equiv3\pmod4) uses (m=1) directly.

At a fixed (m>S^2), all reduced positive ratios (t/s) with (s,t\le S) give distinct residues: a congruence forces (m\mid ts'-t's), whose absolute value is less than (m), and equality of reduced rationals identifies both entries. In the opposite summation order, at fixed auxiliary (q>M) the forbidden roots (p\equiv-m\pmod q) of distinct rows (m\le M) are distinct. Several ratios may activate the same row for a fixed (q) only if their residue conditions coincide, which the first fact excludes. For a small literal example (p=313,m=23,x=84), ((s,t,q)=(3,2,7)) gives ((x,y,z)=(84,13146,1252)). No prime factor of (x) matches an unweighted (q\equiv-1,-p,-p^{-1}\pmod m) target in this row.

## Uniform forbidden mass

Write (L=\log\log X), (M=(\log X)^A), and choose (0<\delta<\min(1,A/2)). Set (S=\lfloor(\log X)^\delta\rfloor) and (H=\lceil5S^2\rceil). Stratify by (p\equiv r\pmod B) with (B=4\operatorname{lcm}(1,\ldots,S)=X^{o(1)}). Keep cells with (r\equiv1\pmod4) and ((r,B)=1), since no other cells contain relevant primes. For each reduced pair (s,t\le S), its admissible rows are
```
H ≤ m ≤ M,    m ≡ −r (mod 4st).
```
Indeed (st\mid\operatorname{lcm}(1,\ldots,S)), because (s,t) are coprime, and those congruences make (st\mid x) and ((st,m)=1). Thus the availability of the **two** factors costs only one modulus (4st).

Fix (\varepsilon>0) small, let (Y=\exp((\log X)^\varepsilon)), (Z=\exp(\log X/L^6)), and let \(\nu_r(q)\) denote the number of excluded roots at auxiliary prime (q\in(Y,Z]). By the two disjointness facts, swapping the sums over (q) and ((m,s,t)) is exact. The [uniform prime-in-progressions estimate](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) in its Siegel–Walfisz range gives a reciprocal-prime mass ( ((1-\varepsilon)L+O(\log L))/\varphi(m)) per triple, with total error (o(1)). The moduli are at most (M\le(\log Y)^{A/\varepsilon}) and the number of triples is polylogarithmic, so the usual exponentially small error after partial summation is uniform in the cell.

Use (1/\varphi(m)\ge1/m). A progression with modulus (4st) contributes
```
Σ_(H≤m≤M, m≡−r mod 4st) 1/m = log(M/H)/(4st) + O(1/H),
```
by monotonicity or partial summation, uniformly in its start residue. Summing the errors costs (O(S^2/H)=O(1)). Möbius inversion gives
```
Σ_(s,t≤S, gcd(s,t)=1) 1/(st) = (log S)^2/ζ(2) + O(log S).
```
For example insert \(\sum_{j\mid(s,t)}\mu(j)\) and expand the squared harmonic sum with cutoff (S/j); the logarithm-weighted series over (j^{-2}) converge. Therefore uniformly over retained cells
```
Σ_(Y<q≤Z) ν_r(q)/q
  ≥ [ (1−ε) δ²(A−2δ)/(4ζ(2)) + o(1) ] L^4.
```

## Truncation and CRT error

Choose any strict (\eta<\delta^2(A-2\delta)/(4\zeta(2))), and choose \(\varepsilon\) sufficiently small to leave a positive margin. In each cell keep whole auxiliary primes until their expected forbidden mass first exceeds (\eta L^4); the overshoot is at most (M/Y=o(1)). A product of at most (k=O(L^4)) selected auxiliary primes lies in the CRT range: the discrepancy after summing all upper Bonferroni terms in a particular cell is at most ((1+(M+1)Z)^k=X^{o(1)}). This follows by summing the (O(1)) remainder per CRT residue vector, with at most (M) forbidden residues at each (q), and each (q) coprime to (B). The independent product is at most (\exp(-\eta L^4)). Truncating at a large enough even (k) adds at most (\mu^{k+1}/(k+1)!), smaller than (\exp(-2\eta L^4)), where \(\mu\) is the retained mass. Summing cell errors still gives (X^{o(1)}); summing main terms costs at most (X\exp(-\eta L^4)). No distribution hypothesis for the input primes (p) in these large CRT moduli is used.

Thus one can take any strict positive exponent constant below (A^3/(108\zeta(2))) for (A\le3), or ((A-2)/(4\zeta(2))) for (A\ge3), optimizing the displayed elementary lower bound. The extra logarithm comes from the second independent harmonic sum of divisor labels; it does not force a witness for each prime.


## Refinement: stagger the ratio cutoff by residual size

[Riemann's independent proof](https://github.com/eliottcassidy2000/math/commit/bf9fa984a0e17aa2d7765de5707313cafcf0c8ed) and [Shannon's independent proof](https://github.com/eliottcassidy2000/math/commit/89824fd586a6af2f6b5c0c2b72af45c37b552c46) give the same quartic power with a uniform lower cutoff for the rows. A staggered cutoff gives a larger explicit coefficient. Put
\[
\mathcal C=\frac{1}{\zeta(2)}\prod_{\ell\ {\rm odd\ prime}}\left(1+\frac1{\ell(\ell+1)}\right).
\]
One may take any strict positive coefficient under \(\mathcal C A^3/48\) for \(A\le2\), or under \(\mathcal C (A-4/3)/4\) for \(A\ge2\).

All labels are still bounded by \(S=(\log X)^\delta\), with \(\delta<\min(1,A/2)\), so the original cell modulus applies. For each pair separately set its row cutoff to \(H_{s,t}=5\max(s,t)^2\). For a fixed row, all permitted labels have height at most \(\sqrt{m/5}\), so the original injectivity check still holds. The progression error \(O(1/H_{s,t})\) now sums to \(O(\log S)\): there are at most \(2j\) pairs with maximum \(j\).

To retain part of the Euler weight, use \(1/\varphi(m)=m^{-1}\sum_{b\mid m}\mu(b)^2/\varphi(b)\) and keep only \(b\le B_*\) for a fixed cutoff \(B_*\). A summand can occur only if \((b,4st)=1\), since the prescribed row is a unit modulo \(4st\). For such \(b\), CRT gives one progression modulo \(4stb\), whose harmonic sum is \((AL-2\log\max(s,t)-\log5)/(4stb)+O(1/H_{s,t})\), uniformly. For any fixed odd \(b\), put \(u=\log U\). The coprime pair sum with \(s,t\le U\) and \((st,b)=1\) has leading term
\[
 u^2 C_b+O_b(u+1),\qquad
 C_b=\frac{1}{\zeta(2)}\prod_{\ell\mid b}\frac{\ell-1}{\ell+1}.
\]
Indeed \(\sum_{n\le V,(n,b)=1}1/n=(\varphi(b)/b)\log V+O_b(1)\); Möbius inversion for \((s,t)=1\) now runs only over divisors coprime to \(b\). Partial summation with the staggered log weight gives the main term \(C_b\delta^2(A-\frac43\delta)L^3\), with error \(O_b(L^2)\). Equivalently the expression integrates \(2u(AL-2u)\) from \(0\) to \(\delta L\).

Sum these main terms with weights \(\mu(b)^2/(b\varphi(b))\), odd \(b\le B_*\), and apply the same reciprocal-prime factor \((1-\varepsilon)L+O(\log L)\) and Bonferroni truncation. The factor \(1/4\) from the mesh is unchanged. Taking \(B_*\) large then \(\varepsilon\) small makes the leading constant as close as desired to \(\mathcal C\delta^2(A-\frac43\delta)/4\), since the absolutely convergent local factor at odd \(\ell\) is \(1+(\ell-1)/(\ell(\ell-1)(\ell+1))\). Finally let \(\delta\) approach \(\min(1,A/2)\). No asymptotic for primes in the multiplied final CRT moduli is used here.

## Finite checks

The replay finds the explicit identity above and validates injectivity of reduced ratios across 402 moduli-and-width instances (9,320 ratios). These finite checks are separate from the analytic asymptotic proof.

```js
const f=(n)=>{let A=[];for(let p=2;p*p<=n;p++)if(n%p===0){A.push(p);while(n%p===0)n/=p;}if(n>1)A.push(n);return A};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function fixture(){
 for(let p=5;p<15000;p+=4)if(f(p).length===1){
  for(let m=11;m<=Math.min(p/2,200);m+=4){
   const x=(p+m)/4, Q=f(x);
   if(Q.some(q=>[-1,-p].some(v=>(q-v)%m===0)||(q*p+1)%m===0))continue;
   for(let s=2;x%s===0||s*s<m;s++){
    if(s*s>=m)break;if(x%s)continue;
    for(let t=2;t*t<m;t++)if(x%t===0&&gcd(s,t)===1){
     for(const q of Q)if(q>Math.max(s,t)&&(q*s+t)%m===0){
      const d=x*q*s/t,e=x*t/(q*s),y=p*(x+d)/m,z=p*(x+e)/m;
      if([d,e,y,z].some(a=>!Number.isInteger(a)))throw Error("integral");
      return {p,m,x,s,t,q,d,e,y,z};
     }
    }
   }
  }
 }
}
const T=fixture();const {p,x,y,z}=Object.fromEntries(Object.entries(T).map(([k,v])=>[k,BigInt(v)]));
if(4n*x*y*z!==p*(x*y+x*z+y*z))throw Error("identity");
let cases=0,pairs=0;
for(let S=2;S<=10;S++)for(let m=S*S+1;m<=3*S*S+3;m+=2){
 const ratios=new Set();
 for(let s=1;s<=S;s++)for(let t=1;t<=S;t++)if(gcd(s,t)===1&&gcd(s*t,m)===1){
  let u=1;while(u*s%m!==1)u++;
  const z=t*u%m;if(ratios.has(z))throw Error([S,m,s,t]);ratios.add(z);pairs++;
 }
 cases++;
}
console.log({T,cases,pairs});```
