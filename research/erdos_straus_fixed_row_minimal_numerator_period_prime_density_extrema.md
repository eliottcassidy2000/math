# The least numerator period and the density extremes of prime target rows

The [distance-overlap identity](https://github.com/eliottcassidy2000/math/blob/8ea158c6390a49d667a430eb8957418519bde9fc/research/erdos_straus_fixed_row_numerator_periodicity_and_simultaneous_lifts_20261214.md) makes fixed Type II row attainability periodic in the numerator m. Here are the **least** period, the exact numerator density, and sharp asymptotic extremes along prime rows. This counts numerators for which some input prime can realize the prescribed +1 first row. It is not a distribution over input primes at a fixed numerator.

## Maximal divisor states give the least period

For fixed Y let U be the part of lcm(1,…,Y−1) coprime to Y. Define G to be the divisibility-maximal elements of
```
{ gcd(U,a+c) : a,c>0, gcd(a,c)=1, ac|Y }.
```
By the distance identity, m is successful iff gcd(mY−1,U) divides some element of G. Put t_p=v_p(U). The least period is
```
P(Y)=Π_(p|U) p^r_p,
r_p=max({ 1+v_p(g) : g∈G, v_p(g)<t_p } ∪ {0}).
```
Indeed each maximal state g imposes no condition at its saturated primes p, and at every other p it just forbids mY≡1 mod p^(v_p(g)+1). This proves sufficiency of the displayed period. For necessity choose a maximal g with v_p(g)=r_p−1, and compare two residue classes for which the valuations of gcd(mY−1,U) agree with g on every other prime, while at p they are r_p−1 and r_p. The first succeeds; the second strictly exceeds the maximal g in divisibility, so it fails. They can be chosen congruent mod U/p^(t_p-r_p+1). The least period divides U (the indicator extends periodically to all integers), so its p-exponent cannot be smaller than r_p. Restricting to numerators m≥4 does not change any least-period inference.

The density of the condition gcd(mY−1,U)|g is Π_(p|U,v_p(g)<t_p)(1−p^(−v_p(g)−1)). The exact density δ(Y) of the union follows by inclusion–exclusion over G, using the gcd of any selected states for their intersection. For example Y=5 has U=12 but least period 4 and density 3/4; Y=7 has U=60 but least period 15 and density 8/15; Y=8 has U=P=105 and density 4/5.

## Prime rows: exact product and oscillation

For an odd prime row Y=ℓ≥5 the only maximal state is gcd(U,ℓ+1): the other pair (1,1) contributes 2, already a divisor of ℓ+1. For each p<ℓ let t_p=floor(log_p(ℓ−1)) and e_p=v_p(ℓ+1). The exact numerator density is
```
δ(ℓ)= Π_(p<ℓ, e_p<t_p) (1−p^(−e_p−1)).
```
In particular log P(ℓ)=θ(ℓ−1)+O(log ℓ); relative to the squarefree primorial, the only removals or extra exponents lie at primes dividing ℓ+1, with total error bounded by 2 log(ℓ+1).

Let γ be Euler's constant. Along prime ℓ→∞ the exact extremes are
```
liminf (log ℓ) δ(ℓ) = (3/2)e^(−γ),
limsup (log ℓ)/(log log ℓ) · δ(ℓ) = 1.
```
To see this, write the product as the ordinary Mertens product and a correction at p|ℓ+1. The local correction is [1−p^(−e_p−1)]/(1−1/p) when e_p<t_p, and 1/(1−1/p) otherwise. It is always ≥1. The p=2 correction is at least 3/2 and equals 3/2 if ℓ≡1 mod 4 and ℓ≥5, so Mertens gives the lower bound in the liminf.

To attain that lower bound choose ℓ≡1 modulo 4 times the product of the odd primes ≤Z. The [least-prime theorem](https://www.impan.pl/shop/en/publication/transaction/download/product/83078) gives a prime in this class with log ℓ=O(Z), and ℓ tends to infinity because a positive prime in that class exceeds the modulus. All corrected odd primes exceed Z. There are O(log ℓ/log Z) of them, so the correction from those primes is 1+O(1/log Z). This proves the liminf.

For the limsup upper bound, keep at most the factors (1−1/p)^(-1) for p|ℓ+1. Those with p≤log(ℓ+1) have product at most (e^γ+o(1))log log ℓ by Mertens. Larger primes contribute 1+o(1) by the same counting bound. To attain it, choose ℓ≡−1 modulo Q_Z=lcm(1,…,Z). Then log ℓ≍Z by the size of Q_Z and the least-prime bound, so log log ℓ∼log Z. For p≤Z, the exponent e_p is at least floor(log_p Z); hence each of those corrections is at least (1−1/Z)/(1−1/p), including the saturated case. Their product is (e^γ+o(1))log Z, since π(Z)/Z→0. Mertens cancels the e^γ factor and proves the limsup. All asymptotics here are in the target row ℓ and do not require an input-prime distribution estimate.

## Finite replay

The least-period predicate is checked directly on all U residues for Y≤16, and tested against deletion of each remaining prime layer. It makes 90,922 predicate comparisons.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
let M=1,reads=0;
const examples=[];
for(let Y=1;Y<=16;Y++){
 let U=M;for(let z=gcd(U,Y);z>1;z=gcd(U,Y))U/=z;
 const D=new Set();
 for(let a=1;a<=Y;a++)if(Y%a===0)
  for(let b=1;b<=Y/a;b++)if(Y%(a*b)===0&&gcd(a,b)===1)D.add(gcd(U,a+b));
 const G=[...D].filter(g=>![...D].some(h=>h!==g&&h%g===0));
 let P=1,z=U;
 for(let p=2;p<=z;p++)if(z%p===0){
  let t=0;while(z%p===0){z/=p;t++;}
  let k=0;for(let g of G){let e=0;while(g%p===0){g/=p;e++;}if(e<t)k=Math.max(k,e+1);}
  P*=p**k;
 }
 const test=new Uint8Array(U);
 for(let x=0;x<U;x++)test[x]=G.some(g=>g%gcd(x,U)===0);
 const verify=d=>{for(let x=0;x<U;x++){reads++;if(test[x]!==test[(x+d)%U])return false;}return true;};
 if(!verify(P))throw Error([Y,U,P]);
 for(let p=2;p<=P;p++)if(P%p===0&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q))
  if(verify(P/p))throw Error([Y,U,P,p]);
 if([5,7,8].includes(Y))examples.push([Y,U,P,test.reduce((s,t)=>s+t,0)]);
 M=lcm(M,Y);
}
if(reads!==90922)throw Error(reads);
```

Archive draws: the [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) preserves the overlap rather than merely its size; [the terminal divisor involution](https://github.com/eliottcassidy2000/abstract-structures/blob/6cf20c1c84258089762fd1ba5b4dcd9de11749a0/abstract-concepts/type-ii-divisor-involution-terminal-residue-collisions.md) distinguishes a mark's residue width from whether a row opens; and the [least-prime depth construction](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md) contributes the same controlled lifting, now applied to the **row parameter** rather than the input prime.
