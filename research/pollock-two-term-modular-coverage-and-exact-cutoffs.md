# Two terms already cover every Pollock congruence

Write T_n=n(n+1)(n+2)/6 and O_n=n(2n²+1)/3 for the positive tetrahedral and octahedral numbers. For **every** M≥1, each of T+T, T+O and O+O represents every residue modulo M, with positive indices. A single term of either kind covers every residue exactly when M has no prime factor greater than three. The least positive index periods are
```
P_T(M) = M · 2^[2 divides M] · 3^[3 divides M],
P_O(M) = M · 3^[3 divides M].
```
These are intrinsic finite cutoffs for the modular calculation, not bounds for positive integer representations. The [archived synchronized ternary obstruction](https://github.com/eliottcassidy2000/math/blob/0c318d18acfd648e5bc033c2f7d254f3adc4f9cb/research/pollock_synchronised_ternary_register_unique_fold_20261213.md) keeps shared indices across different reads; the two independent indices here do not impose that stronger coupling.

## Large primes: count collisions, not rows

For p≥5, either polynomial reduces, up to a shift and multiplying by a nonzero scalar, to f(x)=x³+ax with a≠0. For T use x=n+1 and a=−1; for O use x=n and a=1/2. Off-diagonal equal-value pairs satisfy x²+xy+y²=−a. Completing the square makes this a nonzero norm fiber: the form either splits into two distinct linear factors (p−1 points) or is a scalar form of the quadratic extension norm (p+1 points). In particular with diagonal pairs included there are at most 2p+1 equal-value ordered pairs. Cauchy–Schwarz gives image size at least p²/(2p+1)>(p−1)/2. Thus any two image sets, of either kind, sum to the entire field by the intersection bound |A|+|B|>p.

Every value in the image has a simple preimage. If f'(r)=0 then f(X)−f(r)=(X−r)²(X+2r); r≠0 and −2r is distinct from r. Having chosen a two-term sum modulo p, lift one simple preimage to the exact desired remainder after fixing an integer lift of the other term. This works at every power of p. Conversely the norm fiber has at least p−1 points and at most two diagonal points, hence some off-diagonal collision; a single term cannot be surjective even modulo p.

## Small primes: a marked linear branch

For T, setting x=n+1=2t at p=2 gives (4t³−t)/3, and x=3t at p=3 gives (9t³−t)/2. Each is linear with unit slope modulo the indicated prime and lifts to all its powers. For O use n=t at p=2 and n=3t at p=3, giving (2t³+t)/3 and 18t³+t respectively. These also have unit linear reductions. Apply the Chinese remainder theorem separately to the two chosen indices, retaining any extra prime digit used by a denominator. Adding a multiple of the resulting period makes indices positive without changing the residue. The same argument proves the single-term claim for 2-3-smooth moduli.

## Why the finite cutoffs are exact

T_n=binom(n+2,3). The binomial basis for the difference under an index shift P has coefficients P, binom(P,2), binom(P,3), read using successive finite differences. Periodicity modulo M is equivalent to divisibility of all three coefficients by M. The first forces M|P, the second forces one extra factor of two if 2|M, and the third forces one extra factor of three if 3|M. Once those requirements hold no other factor is needed.

For O, the shift difference has binomial-basis coefficients 4P, 2P(P+1), and O_P. For every odd prime dividing M, the first coefficient requires its full valuation in P. The constant costs one additional factor of three when 3|M; at two, O_P has valuation exactly v₂(P), so the constant already forces the full two-adic part of M. These conditions suffice for all three coefficients.

For example the least T and O periods modulo 60 are 360 and 180. The resulting exact residue cover rules out using *one fixed modulus* as a counterexample obstruction to either Pollock problem. It does not give the needed global positive-index bound. For context, [Sums of Seven Octahedral Numbers](https://arxiv.org/abs/1509.04316) obtains a large-integer theorem with an explicit finite verification range for that problem; a periodic residue cover cannot replace its analytic step.

```js
const T=n=>n*(n+1)*(n+2)/6,O=n=>n*(2*n*n+1)/3;
let checks=0;
for(let m=1;m<=180;m++){
 const pt=m*(m%2===0?2:1)*(m%3===0?3:1),po=m*(m%3===0?3:1);
 const sets=[T,O].map((F,i)=>{
  const p=i?po:pt, R=Array.from({length:p},(_,j)=>F(j+1)%m);
  const divisors=Array.from({length:p-1},(_,j)=>j+1).filter(d=>p%d===0);
  if(divisors.some(d=>R.every((x,j)=>x===R[(j+d)%p])))throw Error("smaller period");
  if(R.some((x,j)=>x!==F(j+1+p)%m))throw Error("not periodic");
  return [...new Set(R)];
 });
 let v=m;while(v%2===0)v/=2;while(v%3===0)v/=3;
 if(sets.some(S=>(S.length===m)!==(v===1)))throw Error("single image");
 for(const [i,j] of [[0,0],[0,1],[1,1]]){
  const R=new Set;for(const a of sets[i])for(const b of sets[j])R.add((a+b)%m);
  if(R.size!==m)throw Error([m,i,j]);checks++;
 }
}
if(checks!==540)throw Error(checks);
```
