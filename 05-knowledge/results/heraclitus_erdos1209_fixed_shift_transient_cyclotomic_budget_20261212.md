# Erdős #1209: fixed integer shifts pay a cyclotomic budget for transient hits

This extends [Erdős's profinite preperiod programming](https://github.com/eliottcassidy2000/math/blob/3049e1738a8e35957912765d7c1a2900b017ce8e/05-knowledge/results/erdos1209_fermat_preperiod_programming_obstruction_erdos_20261212.md) from the same Fermat level to arbitrary transient primes, including those with an odd order component. It concerns a fixed ordinary integer n>1, unlike the Haar argument. The [existence conjecture](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d) still needs control of square witnesses whose residual orders grow quickly.

Write X_k=2^(2^k). At an odd prime p write ord_p(2)=2^α m, m odd. A hit p² | n+X_k is called transient if k<α. The 2-adic component is unchanged when passing from p to p², and such a prime can hit at only one time: an equality between X_k and any X_l at p would require 2^k≡2^l mod 2^α, which singles out k<α.

### Order and valuation transfer to the fixed shift

For every transient hit set j=α−k−1. The order d of n mod p is
```
d = m                    if j=0,
d = 2^(j+1) m             if j≥1.
```
Indeed 2^(2^k) has order 2^(j+1)m, and multiplying by −1 removes its 2-part exactly when that 2-part has order two; it leaves an order of 2-adic valuation at least two unchanged. This uses only the reduction mod p.

At any hit, transient or not, n^(p−1)≡(2^(p−1))^(2^k) modulo p². Since 2^k is a p-adic unit, the Fermat quotient of n vanishes mod p exactly when that of 2 does. More generally at a hit modulo p^b, the valuations of n^(p−1)−1 and 2^(p−1)−1 agree after truncation at b, by binomial expansion (or LTE). Thus the exceptional primes here are simultaneously Wieferich in both bases.

As d is prime to p and no proper divisor of d supports p in n^d−1, all its valuation there belongs to Φ_d(n). Moreover v_p(Φ_d(n))=v_p(n^(p−1)−1), since (p−1)/d is prime to p. Thus a hit spends one factor p in Φ_d(n), and spends at least p² if it is Wieferich.

### Finite and growing budgets

For any fixed residual order d and finite set of transient square-hit primes with that d,
```
sum_p [1 + 1_(base-2 Wieferich p)] (α_p+log₂ m_p)
    ≤ log₂ Φ_d(n) ≤ φ(d) log₂(n+1).
```
The product of the witnessed primes with the indicated powers divides Φ_d(n); also p>2^α m because ord_p(2)|p−1. The second bound follows directly from the complex roots of Φ_d. This recovers the previous same-level estimate when m=1 and j=0, because Φ_1(n)=n−1, and handles off-level witnesses by changing the integer factor rather than ignoring them.

For all k≥K, at most
```
[log₂(n+1)/(K+1)] sum_{d≤B} φ(d)
```
distinct times can have even one transient witness of residual order at most B: keep one witness per such time, which uses distinct primes, and charge at least K+1 per witness. In a window [K,2K] this is o(K) for each fixed n and B=o(K). With fixed odd order component m or fixed distance j from the stabilized phase, the separate cyclotomic budgets also give explicit finite cutoffs as soon as the other parameter is bounded. In particular an off-level Fermat-prime witness (m=1, j≥1) must divide n^(2^j)+1; for bounded shift n, the jump from its original Fermat level cannot remain bounded as k grows.

The squarefree conjecture remains open here. Neither the large-residual-order transient witnesses nor the stationary witnesses are controlled by this finite-order budget.

Replay: 707 transient residues at primes up to 4,000, including the two Wieferich lifts, checked by exact modular powers.

```js
const vp2=n=>{let k=0;while(n%2===0){n/=2;k++;}return [k,n];};
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;};
const pow=(a,b,m)=>{let z=1n;while(b){if(b&1)z=z*a%m;a=a*a%m;b>>=1;}return z;};
const order=(a,p)=>{let x=a%p,k=1;while(x!==1){x=x*a%p;k++;}return k;};
let tests=0,lifts=0;
for(let p=3;p<=4000;p+=2)if(prime(p)){
 const [alpha,m]=vp2(order(2,p)),q=BigInt(p),Q=q*q;
 const wie=pow(2n,p-1,Q)===1n;
 let x=2n;
 for(let k=0;k<alpha;k++){
  const n=Q-x,d=k===alpha-1?m:(1<<(alpha-k))*m;
  if(order(Number(n%q),p)!==d||pow(n,d,q)!==1n||(pow(n,d,Q)===1n)!==wie
   ||(pow(n,p-1,Q)===1n)!==wie)throw Error(p+':'+k);
  tests++;lifts+=Number(wie);x=x*x%Q;
 }
}
return {tests,lifts};
```
