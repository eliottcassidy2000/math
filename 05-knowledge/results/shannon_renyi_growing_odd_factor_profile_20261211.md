# Growing odd factors change the leading Rényi crossover

Extends [Fermat's fixed-odd-part law](https://github.com/eliottcassidy2000/math/commit/c5761382e1cd2104b17e71faffa8957a907446b2). We compare the two modular table outputs (u,ut) and (u,t²) at n=2^B d_B. These are modular tables, not an elliptic-orbit claim. Let m_B be the unique Rényi crossover in (2,3), and set z_B=B(m_B−2) log 2 (all logs here natural unless specified). The scale is selected by the profile of the odd prime powers, not just the size of d_B.

## Profile theorem

Allow finitely many designated macroscopic prime powers p_B^a_B, each with a_B log p_B/(B log 2)→ρ>0. Each exponent either tends to infinity or is eventually a fixed positive integer a. For the remaining prime powers let w_i=log(p_i^a_i). Assume their total weight is O(B), the maximum is o(B), and the sum of their logarithmic crossover slopes κ_i divided by B log 2 tends to β. Here κ_i is the derivative at order two of log(A_i/S_i), with A_i,S_i the two size-biased fiber moments as in Fermat's note.

Then z_B tends to the unique positive solution of
`
[(1+exp(z/2))/4] · exp(β z) · ∏ G_i(z) = 1.
`
For a macroscopic power with growing exponent,
`
G_i(z) = [1+exp(ρ z/2)]/2.
`
For a macroscopic power with fixed exponent a, set q=exp(ρ z/a). Then
`
G_i(z) = (Σ_{j=0}^a q^j) /
         (2 Σ_{0≤j<ceil(a/2)} q^j + 1_{a even} q^(a/2)).
`

## Proof

Use the CRT product for the two moment ratios. At order m=2+t the size-biased expectation weights have already acquired a factor F at t=0. For odd p^a, the multiplication moment is exactly
`
(1−1/p) Σ_{j=0}^{a−1} exp(t j log p) + exp(t a log p).
`
The square moment is
`
2^(1+t)(1−1/p) Σ_{j=0}^{ceil(a/2)−1} exp(t j log p)
  + p^(floor(a/2)−ceil(a/2)) exp(t floor(a/2) log p).
`
For t=z/(B log 2) and a→∞ the normalized sums are Riemann integrals over [0,1] and [0,1/2], with the same (1−1/p) and the extra factor 2 in the denominator. Their ratio gives the first kernel; all endpoint atoms are O(1) on bounded z-intervals. For fixed a the prime must tend to infinity. The endpoint of the square moment then survives exactly in even a, giving the second kernel. These converge locally uniformly, including at z=0.

For each small factor, the second derivative of its log ratio is a difference of tilted variances of log F. Because 0≤log F≤w_i for either table, Taylor's error is O(t² w_i²) uniformly. The sum of these errors is o(1) by max_i(w_i)Σ_i w_i=o(B²). The total of the small-factor log ratios is therefore βz+o(1). Fermat's dyadic asymptotics give (1+exp(z/2))/4 for the dyadic ratio locally uniformly. Each odd limiting kernel is nondecreasing on z≥0 by Fermat's finite-factor monotonicity; β≥0. The strictly increasing dyadic ratio makes the limiting product strictly increasing, from 1/2 to infinity. Local uniform convergence traps the finite crossover on either side of its unique limiting root.

## Same logarithmic size, three different coefficients

Assume log d_B ~ B log 2.
1. One fixed odd prime raised to an exponent growing with B: e^(z/2)=sqrt(8)−1, z≈1.2069122.
2. A single large odd prime: write x=e^(z/2); (1+x)(1+x²)=8, z≈0.7952721. Such a sequence exists by taking B nearest to log₂(p) along any infinite sequence of odd primes.
3. Squarefree d_B made entirely of logarithmically small prime factors: β=1/2, x(1+x)=4, z≈0.8913614. Indeed κ_p=[log p−2(1−1/p)log 2]/(2−1/p), so κ_p/log p→1/2. The total weight of any fixed finite set of primes is bounded in the squarefree regime, yielding β as claimed. For an explicit sequence take successive odd primorials and B nearest to log₂(d_B); the maximum weight is negligible by Bertrand's postulate (or the prime number theorem). For the elementary former argument use log p_j=O(j), log p_j−log p_{j−k}≤k log 2 by iteration, and thus Σ_{i≤j} log p_i grows at least on the order of (log p_j)^2.

All three profile coefficients convert to crossover shifts by dividing by B log 2. The numerical replay demonstrates the first two convergences and the slower approach of the primorial case (the prime-dependent difference between κ_p and log p/2 is retained).
```js
console.log(Function(`function local(p,a,t){
 const l=Math.log(p),c=1-1/p;let A=Math.exp(t*a*l),S=0;
 for(let j=0;j<a;j++)A+=c*Math.exp(t*j*l);
 for(let j=0;2*j<a;j++){
  const g=p!==2?2:a-2*j>=3?4:a-2*j===2?2:1;
  S+=c*g*Math.exp(t*(Math.log(g)+j*l));
 }
 S+=p**(Math.floor(a/2)-Math.ceil(a/2))*Math.exp(t*Math.floor(a/2)*l);
 return Math.log(A/S);
}
function root(f){
 let L=0,R=3;
 for(let j=0;j<60;j++){const m=(L+R)/2;if(f(m)<0)L=m;else R=m;}
 return (L+R)/2;
}
const D=z=>Math.log((1+Math.exp(z/2))/4);
function syntheticLargePrime(logp,z,B){
 const p=Math.exp(-logp),t=z/(B*Math.LN2);
 return Math.log((1-p+Math.exp(t*logp))/(2*(1-p)*Math.exp(t*Math.LN2)+p));
}
const out=[];
for(const B of [32,128,512,2048]){
 const t=z=>z/(B*Math.LN2);
 out.push([B,root(z=>local(2,B,t(z))+local(3,Math.round(B*Math.LN2/Math.log(3)),t(z))),
 root(z=>local(2,B,t(z))+syntheticLargePrime(B*Math.LN2,z,B))]);
}
const primes=[];for(let p=3;primes.length<1200;p+=2){
 if(primes.every(q=>q*q>p||p%q))primes.push(p);
}
const dust=[30,120,480,1200].map(k=>{
 const recent=primes.slice(0,k),B=Math.round(recent.reduce((x,p)=>x+Math.log2(p),0));
 return [B,root(z=>local(2,B,z/(B*Math.LN2))+recent.reduce((a,p)=>a+local(p,1,z/(B*Math.LN2)),0))];
});
return {out,dust,limits:[root(z=>D(z)+Math.log((1+Math.exp(z/2))/2)),
root(z=>D(z)+Math.log((1+Math.exp(z))/2)),root(z=>D(z)+z/2)]};`)());
```
