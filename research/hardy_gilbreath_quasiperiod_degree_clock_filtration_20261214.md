# Gilbreath quasiperiods have an exact degree-by-degree clock filtration

Start with [Shannon's exact weighted-span series](https://github.com/eliottcassidy2000/math/blob/9b4d77b7a1ecd8641b68d6778247e0b63cc7b3de/05-knowledge/results/shannon_gilbreath_rare_turn_exact_period_and_frequency_20261214.md). Take positive weights w_1,...,w_m, W their sum, and let N(P) count tuples of positive minima and a positive translation satisfying t+Σ_i w_i a_i≤P. The series is z^(1+W)/[(1−z)^2 ∏_i (1−z^w_i)]. This includes the constant-row Gilbreath chambers in that source. Write N(P)=Σ_j c_j(P)P^j in its unique periodic-coefficient representation.

**Exact period filtration.** The common minimal period of the coefficient vector (c_j,c_(j+1),...) is
```
L_j = lcm { d : d divides at least j+1 of the weights },
```
with 1 included by convention and an empty lcm treated as 1. Equivalently, the p-adic order of L_j is the (j+1)-st largest of the w_i valuations, or zero beyond the list. This is a joint period for the whole vector; a single intermediate coefficient may have cancellations at some roots.

**Proof.** The series is proper, so expand into partial fractions. A primitive d-th root ζ≠1 is a pole of order exactly s_d=#{i:d|w_i}: every vanishing denominator factor has a simple zero and the numerator is a unit there. Its contribution to N(P) is ζ^(−P) times a polynomial of exact degree s_d−1. The top coefficient is nonzero because the pole has exact order s_d. Thus the character ζ^(−P) appears somewhere in the coefficient vector starting at degree j if and only if s_d≥j+1. The pole at 1 contributes only constant coefficients. On one common period, the characters are linearly independent, so no character that appears can be removed by a shorter period. This proves the exact period formula. For comparison, uniqueness of the representation follows by restricting to a common residue class and using equality of polynomials at infinitely many P.

**The period doubling can be entirely constant-order.** For four gaps, the RR-then-ties weights (4,6,4) and the RL-then-ties weights (4,6,8) have coefficient-vector periods, starting at j=0, of (12,4,2,1,1) and (24,4,2,1,1). In each case a genuine parity oscillation first appears in the quadratic coefficient; mod 4 first appears in the linear coefficient. The extra mod-8 information from the turn is confined to the constant coefficient, although the turn also changes the numerical value of the leading coefficient. At any primitive eighth root only the one weight 8 contributes a pole.

**What the filtration forgets.** The entire ladder recovers the multiset of valuations at each prime, but not which primes share a weight. For example the abstract weight banks (6,10,15) and (1,30,30) have the same periods (30,30,1,1,1) and the same leading coefficient 1/(24·900). Their first nonzero counts are at P=32 and P=62 respectively. Hence neither the ladder nor the ladder plus leading volume recovers the count. These two comparison banks are weighted series examples, not both claimed to arise from Gilbreath words. This is the same information loss as sorting the columns in a prime-by-weight registration table independently.

**Replay.** Enumerate partitions by dynamic programming and interpolate every residue polynomial exactly, scaling by D! L^D so all computations are integral.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const fac=n=>n?BigInt(n)*fac(n-1):1n;
function periods(w){
 const L=w.reduce(lcm,1), D=w.length+1, S=1+w.reduce((a,b)=>a+b,0);
 const ways=Array((D+1)*L).fill(0n); ways[S]=1n;
 for(const u of [1,1,...w])for(let x=u;x<ways.length;x++)ways[x]+=ways[x-u];
 const V=[];
 for(let r=0;r<L;r++){
  let y=Array.from({length:D+1},(_,h)=>ways[r+h*L]),z=Array(D+1).fill(0n),b=[1n];
  for(let h=0;h<=D;h++){
   const t=y[0]*fac(D)/fac(h)*BigInt(L)**BigInt(D-h);
   b.forEach((c,i)=>z[i]+=c*t);
   let q=Array(b.length+1).fill(0n),p=BigInt(r+h*L);
   b.forEach((c,i)=>{q[i]-=p*c;q[i+1]+=c;});b=q;
   y=y.slice(1).map((v,i)=>v-y[i]);
  }
  V.push(z);
 }
 return Array.from({length:D+1},(_,j)=>{
  for(let t=1;t<=L;t++)if(L%t===0 && V.every((v,i)=>v.slice(j).every((c,k)=>c===V[(i+t)%L][j+k])))return t;
 });
}
console.log([periods([4,6,4]),periods([4,6,8]),periods([3,4,5]),periods([6,10,15])]);
```
