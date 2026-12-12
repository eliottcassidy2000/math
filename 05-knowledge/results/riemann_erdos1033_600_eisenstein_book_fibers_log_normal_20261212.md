# Typical tripartite book fibers are smaller than their mean

2026-12-12. This applies [Hadamard's exact Eisenstein shell count](https://github.com/eliottcassidy2000/math/blob/cf9ab0743fb6ca7671e976adcdd865ca2ba6ccda/05-knowledge/results/hadamard_erdos1033_600_eisenstein_book_fibers_20261212.md) to the distribution over edge counts, rather than to individual fibers. Every graph here is complete tripartite; all its triangles have degree sum 2n. The randomness is uniform over *admissible edge counts*, not over graphs, triangles, or book widths.

Let X=n²/4, and choose m uniformly among the integers above Mantel with a nonempty tripartite width fiber. Let F_n be the number of distinct maximum-book widths at that m. As n→∞ in a fixed residue class mod 3:
```
log F_n = (log 2)/2 · log log X + a fluctuation of size (log 2)√(log log X / 2);
```
after subtracting the displayed center and dividing by the displayed scale, the limit law is standard normal. In particular the typical power of log X is (log 2)/2≈0.3466, while the mean grows as a constant times (log X)^(1/2). This is a sampling distinction, not a bound on either Erdős threshold problem.

## Which edge counts enter the experiment?

Write D=n²−3m. Apart from the balanced point D=0, eligible D lie in (0,X), have D≡n² mod 3, and are represented by the Eisenstein norm, i.e. each prime p≡2 mod 3 has even exponent. Call these integers norms. For norms define P(D)=∏_(p≡1 mod 3)(v_p(D)+1). The exact count is (P(D)+1_(D is a square))/h_n, where h_n=1 if 3|n and 2 otherwise. If 3|n the residue condition selects the norms divisible by 3; otherwise it selects the norms prime to 3 (which automatically are 1 mod 3). This restriction is a single Euler factor, not a distributional assumption on residue classes.

Let χ be the nonprincipal character mod 3. The Dirichlet series for the norms factors as
```
Σ_(D a norm) D^(−s) = ζ(s)^(1/2) L(s,χ)^(1/2)
                      · [(1−3^(−s))^(−1) ∏_(p≡2 mod 3)(1−p^(−2s))^(−1)]^(1/2).
```
Thus their count to X is asymptotic to B X/√log X, with
```
B = [(1/(2√3)) ∏_(p≡2 mod 3)(1−p^(−2))^(−1)]^(1/2).
```
Here L(1,χ)=π/(3√3). The fractions 1/3 and 2/3 respectively remain when imposing 3|D and 3∤D: multiplication by 3 preserves the norm condition, and the cutoffs are X/3 and X. So this also counts what fraction of the formal above-Mantel edge range has any tripartite realization.

## Exponential moments and the logarithmic normal law

For a real exponent z, or complex z near zero, give the norm D weight P(D)^z. On a split prime its Euler factor is Σ_(e≥0)(e+1)^z p^(−es), whose linear term is 2^z p^(−s). Inert primes have only even exponents and the factor at 3 is (1−3^(−s))^(−1). Consequently its Dirichlet series is
```
ζ(s)^λ L(s,χ)^λ H_z(s),       λ = 2^(z−1).
```
The Euler factors of H_z are 1+O_z(p^(−2 Re s)) away from 3, uniformly on compact parameter sets near zero; the product is locally holomorphic for Re s>1/2. At s=1 it is positive for real z and analytic near z=0. Use the [classical holomorphic-factor Selberg–Delange theorem](https://arxiv.org/abs/2010.12929); the L factor is analytic with a branch in the classical zero-free region for the fixed character. This gives a total asymptotic K(z) X(log X)^(λ−1), with K(z)=L(1,χ)^λ H_z(1)/Γ(λ), uniformly for complex z near zero and for each fixed real z. The restriction at 3 again multiplies by the factor 1/3 or 2/3, independently of z. One can see this either as rescaling X by 3 or modifying the single Euler factor.

The square correction and D=0 do not affect the asymptotics: there are O(√X) squares, and on them P(D)=D^{o(1)} by the usual divisor bound. Dividing by the count at z=0 yields the moment formula
```
E F_n^z ~ h_n^(−z) [K(z)/K(0)] (log X)^(2^(z−1)−1/2).
```
As a check, at z=1 the unconditioned Dirichlet series is exactly ζ(s)L(s,χ), so E F_n ~ (π/(3√3 B h_n))√log X. Independently the sum of F over m is the count of integer points in the norm's single sector with one congruence on (a,b); the lattice-point count is πX/(9√3)+O(√X). These constants agree in both congruence cases.

For the limit law expand λ(z) around z=0: λ'(0)=log(2)/2 and λ''(0)=(log 2)^2/2. Substitute z=t/[(log 2)√(log log X/2)] in the moment formula, and center by λ'(0) log log X. The linear term cancels, the quadratic term tends to t²/2, and the analytic prefactor tends to 1. The normalized moment generating function therefore tends to that of the standard normal. The typical exponent and the larger mean exponent are two consequences of the same Euler product, not two different averaging conventions.

**Receipt.** The independent finite replay enumerates sorted part triples through n=180 and checks the count, first moment and second-moment numerator against the prime-factor formula for each order. The limit law is analytic, not a fit to those data. Run in Node; successful completion is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function P(D){
 let p=1,x=D;
 for(let q=2;q*q<=x;q++)if(x%q===0){
  let r=0;while(x%q===0){x/=q;r++;}
  if(q%3===2&&r%2)return 0;
  if(q%3===1)p*=1+r;
 }
 if(x%3===2)return 0;
 return x>1&&x%3===1?2*p:p;
}
let normalizers=[0,0,0];
for(let n=3;n<=180;n++){
 const R=new Map();
 for(let z=1;3*z<=n;z++)for(let y=z;y<=(n-z)/2;y++){
  const x=n-y-z,m=x*y+x*z+y*z;
  if(4*m<=n*n)continue;
  if(!R.has(m))R.set(m,new Set());
  R.get(m).add(x);
 }
 const A=[R.size,0,0];for(const v of R.values()){A[1]+=v.size;A[2]+=v.size**2;}
 const B=[0,0,0];
 for(let m=Math.floor(n*n/4)+1;m<=Math.floor(n*n/3);m++){
  const D=n*n-3*m,p=D?P(D):1;if(!p)continue;
  const f=D?(p+Number(Number.isInteger(Math.sqrt(D))))/(n%3?2:1):1;
  B[0]++;B[1]+=f;B[2]+=f*f;
 }
 for(let j=0;j<3;j++){ok(A[j]===B[j],"finite shadow");normalizers[j]+=A[j];}
}
ok(normalizers[0]>50000&&normalizers[2]>normalizers[1],"missing test cases");
```

## What happens when a graph, rather than an edge count, is sampled?

Uniformly sample an **unlabeled complete tripartite graph** at order n from the above-Mantel family. This means one sorted part-size triple per outcome, with no vertex-label multiplicities. Distinct widths in a fixed fiber are in bijection with the part-size triples: given the largest part, the sum and product of the other two follow from n,m. Thus the induced edge-count law is exactly the F-size-biased uniform edge-count law.

The new moment generating function of log F_n is E F_n^(z+1)/E F_n. The same Euler product is locally uniform near z+1=1, by the identical holomorphic-factor argument. In this model the cumulant exponent is 2^z−1 instead of (2^z−1)/2. Therefore the log-fiber is asymptotically Gaussian with center **(log 2) log log X** and scale **(log 2)√log log X**. Sampling a graph rather than a density doubles the leading mean and variance of the logarithmic statistic. This does not describe sampling a uniformly labelled graph, which weights multiplicities by multinomial coefficients rather than merely weighting by F.

More generally for any fixed positive target exponent a, the large-deviation cost of seeing log F_n/log log X near a is
```
I_c(a) = (a/log 2) log(a/(c log 2)) − a/log 2 + c,
```
where c=1/2 for uniform admissible edge counts and c=1 for uniform unlabelled tripartite graphs. Precisely, first take log of the probability of an interval (a−h,a+h) and divide by log log X, then let h↓0; both outer limits equal −I_c(a). For the upper bound apply Chernoff with the sign of z chosen for the appropriate tail. For the lower bound tilt by F^z with z=log₂(a/(c log 2)). The tilted moment formula concentrates the scaled log at a (e.g. apply Chernoff to ±small offsets of z). Undoing that tilt over the interval gives the Legendre value up to O(|z|h). The strictly positive a condition avoids needing one-sided statements at the endpoint. The rate function vanishes exactly at each model's typical exponent.
