# One marked Gilbreath forecast can require every phase as a linear state

This extends [Shannon's cap-two hidden-clock result](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8). The atlas [inverse Ducci clock](https://github.com/eliottcassidy2000/abstract-structures/blob/6a44686bd8d68b8e32685a022bb088c674567ed2/abstract-concepts/gilbreath-temporal-ducci-inverse-ring-period.md) distinguishes a measured time period from the annihilator controlling linear transfer. Here the same distinction can be tested at every dyadic lag: do *all* the Fourier modes survive, or just one primitive mode?

Let p be the probability of raw input 1, q the conditional probability of raw input 2 given it is even, c=1−2q, with all three input heights having positive probability. At lag s=2^r after an observed run of n zeros the height-two probability has the form
```
 H(n) = (1−p)^(s+1) (1−c^K(n))/2,
 K(n) = 2^popcount(n mod s) + [n mod (2s) < s].
```
This is the all-even gate and divided Pascal XOR from the source. Let M=2s.

**Theorem.** If c≠0 is not an algebraic unit, the M-shift Hankel matrix (H(i+j))_(0≤i,j<M) has rank exactly M. In particular this holds for every biased rational conditional even law. An algebraic unit means a nonzero algebraic number for which both it and its inverse are algebraic integers. Even at an algebraic unit c of degree D with 0<|c|<1, the rank is at least 2^r/D.

**Proof of full rank.** For any nontrivial M-th root of unity z the constant term in H has zero Fourier transform; the remaining transform is a nonzero scalar times
```
 P_z(c) = sum_(n=0)^(M−1) z^n c^K(n).
```
The smallest exponent K=1 occurs only at n=s, and the largest exponent K=s+1 occurs only at n=s−1, including s=1. Divide P_z(X) by X. Its constant and leading coefficients are therefore both roots of unity. If c≠0 were a root, divide by the leading coefficient to find that c is integral over the ring of algebraic integers. Apply the same argument to the reversed polynomial, whose leading coefficient is the old constant, to find that c^(−1) is integral. Both conclusions give algebraic integers by transitivity, so c would be an algebraic unit. This also excludes transcendental zeros. The trivial mode is positive, because every H(n)>0. Reversing one circular index turns the Hankel matrix into the usual circulant, whose complex rank is the number of nonzero Fourier modes.

**Exceptional-bias lower bound.** Swapping n and n+s changes K by one, so period M is least for all 0<|c|<1. Some Fourier coefficient at a primitive M-th root z is nonzero: if only even frequency indices survived, s would be a period. The automorphisms of Q(c,z) fixing Q(c) preserve nonvanishing and give at least [Q(c,z):Q(c)] ≥ phi(M)/D distinct primitive frequencies. This yields the asserted bound. It does not classify cancellations at real algebraic units.

**Meaning of the rank.** Any d-state linear predictor matching this one probability for every zero-run length must have d≥rank(H(i+j)): from a d-state hidden Markov representation the sequence is pi (Q/a)^n v where a=P(raw zero) and Q is the zero-emission matrix. Its Hankel matrix splits through d dimensions. For a rational biased law, even matching the first 2M−1 zero-run lengths at this *single* lag forces d≥M. An M-phase deterministic cycle realizes that one conditional read, so M is sharp for the scalar problem, not a realization of the full stochastic process. No bound on approximate prediction or actual-prime frequencies is claimed.

## Exact arithmetic replay

For six rational biases, enumerate the Fourier polynomial remainders modulo all dyadic cyclotomic polynomials at eleven lag scales. Degree phi(d) irreducibility over Q makes each nonzero reduced vector an exact check of all its primitive d-th modes. The 462 checks include the trivial mode:
```js
let checks=0;
const pop=x=>{let h=0;while(x){x&=x-1;h++}return h;};
for(let r=0;r<=10;r++)for(const [u,v] of [[1,2],[-1,2],[2,3],[-2,3],[3,5],[-3,5]]){
 const s=2**r,M=2*s,H=s+1, U=[1n],V=[1n];
 for(let k=1;k<=H;k++){U.push(U.at(-1)*BigInt(u));V.push(V.at(-1)*BigInt(v))}
 const f=Array.from({length:M},(_,n)=>{
  const k=2**pop(n%s)+(n<s?1:0);
  return V[H]-U[k]*V[H-k];
 });
 if(f.reduce((a,b)=>a+b,0n)===0n)throw Error("DC");
 checks++;
 for(let d=2;d<=M;d*=2){
  const coeff=Array(d/2).fill(0n);
  for(let n=0;n<M;n++){
   const k=n%d;coeff[k%(d/2)]+=k<d/2?f[n]:-f[n];
  }
  if(coeff.every(x=>x===0n))throw Error([r,u,v,d]);
  checks++;
 }
}
console.log(checks);
```
