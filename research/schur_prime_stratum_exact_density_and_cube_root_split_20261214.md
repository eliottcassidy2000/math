# Perfect prime Schur strata have density 7/144

The [cubic-character packing theorem](https://github.com/eliottcassidy2000/math/commit/7495657d60df768162344eba9afed57157344ebf) makes the perfect **odd unit-stratum** condition exact: ord_p(2) is odd and 3 divides the index (p−1)/ord_p(2). The [literal root density on p≡7 mod 8](https://github.com/eliottcassidy2000/math/commit/3da4ea61f3bbbca02a4cd97811fa1b1b9fa2d7b7) established 1/32 on that one slice. The full exact relative natural densities among primes are:

| Property | Density |
|---|---:|
| Odd doubling order and perfect unit-stratum packing | 7/144 |
| Odd order and a literal primitive cube root survives in the quotient | 7/192 |
| Perfect packing with odd order but no surviving literal cube root | 7/576 |

Thus literal cube-root packets account for exactly three quarters of the prime strata where a perfect odd Schur packing exists. This does not classify prime gcds at which a *rounded* route bound is sharp without a perfect unit-stratum packing.

## Independence of the two finite tests

Fix a=v₂(p−1)≥1. The condition of odd order is that 2 be a 2^a-th power, with exact a read in the Galois field
```
L_a=Q(ζ_(2^(a+1)), 2^(1/2^a)).
```
It is a 2-extension unramified away from 2 (by the cyclotomic and binomial discriminants).

Separately fix b=v₃(p−1)≥1 and 0≤c≤b. Write v₃(index)≥c for the condition that 2 be a 3^c-th power modulo p. It is read with exact b in
```
M_(b,c)=Q(ζ_(3^(b+1)), 2^(1/3^c)).
```
Over its cyclotomic base the radical degree is 3^c by Eisenstein at a prime over 2, and the radical subgroup is cyclic. Complex conjugation inverts that subgroup (choose the positive real radical), so commutators contain it. The intersection with L_a is a Galois 2-extension of Q, hence its Galois quotient kills that whole 3-subgroup. It therefore lies in the cyclotomic base of M_(b,c), which is unramified away from 3. It also lies in L_a, so is unramified at every finite prime. More explicitly the only possible nontrivial 2-subextension of Q(ζ_(3^(b+1))) is Q(√−3), ramified at 3. The intersection is trivial. This is the independent-coordinate distinction in the [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md), here verified at the full Galois extensions rather than just on their abelian clock readings.

## Counts and tails

By [Chebotarëv](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) the two finite Frobenius conditions are independent. For the 3-side with exact b and index valuation at least c, the density is
```
2 / [3^c φ(3^(b+1))] = 3^(−b−c).
```
Indeed the radical splitting field Q(ζ_(3^c),2^(1/3^c)) must have trivial Frobenius. The two cyclotomic classes at exact depth b are trivial modulo 3^c, and each has exactly one compatible element above it fixing that splitting field. Their lifts are central, since both restrictions are central. Thus exact index valuation c<b is obtained by subtracting the next threshold, giving 2·3^(−b−c−1), while c=b has density 9^(−b).

Sum the independent 2-side over a. The sum is [Hasse's natural density 7/24](https://arxiv.org/pdf/2003.00782#page=16). Both sums can be interchanged with the prime density limit: truncation at a>A or b>B is contained respectively in the progressions p≡1 mod 2^(A+1) or p≡1 mod 3^(B+1), whose densities tend to zero. In particular:
- Perfect packing requires c≥1: Σ_{b≥1}3^(−b−1)=1/6, so the density is 7/144.
- Literal cube roots surviving requires c=b (equivalently no 3 in the order): Σ_{b≥1}9^(−b)=1/8, giving 7/192.
- Subtract for 7/576. Among odd-order primes, higher index precision v₃(index)≥j has total relative prime density 7/(16·9^j) for every j≥1.

The independence is about precisely these finite Galois conditions and their controlled tails. It does not assert statistical independence of arbitrary prime data or invoke an unproved primitive-root conjecture.

## Numerical check

Among primes at least five through one million: 78,496 total, 22,947 odd order, 3,819 perfect, 2,849 literal, 970 nonliteral.
```js
const got=(()=>{
const N=1000000,A=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!A[p])for(let j=p*p;j<=N;j+=p)A[j]=1;
const pow=(a,n,p)=>{let r=1;for(;n;n>>=1,a=a*a%p)if(n&1)r=r*a%p;return r;};
let odd=0,literal=0,all=0,P=0,by={};
for(let p=5;p<=N;p++)if(!A[p]){
 P++;let q=p-1,a=0;while(q%2===0){q/=2;a++;}
 if(pow(2,q,p)!==1)continue;odd++;
 let b=0,d=p-1;while(d%3===0){d/=3;b++;}
 if(!b||pow(2,(p-1)/3,p)!==1)continue;all++;
 let c=1;while(c<b&&pow(2,(p-1)/3**(c+1),p)===1)c++;
 if(c===b)literal++;
 const k=[a,b,c].join(",");by[k]=(by[k]||0)+1;
}
return [P,odd,all,literal,all-literal];
})();
if(got.join()!=="78496,22947,3819,2849,970")throw Error("density replay");
```
