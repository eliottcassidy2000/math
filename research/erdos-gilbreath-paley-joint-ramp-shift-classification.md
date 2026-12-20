# Classifying the shifts in the joint Paley ramp wheel

In the [joint single-seam / two-ramp construction](https://github.com/eliottcassidy2000/math/blob/b8b539c576bca7f39d38ee44676fc87d7772d331/research/shannon-gilbreath-elliptic-trace-joint-ramp-phase.md), place the single-seam center at y−d in full prime coordinates. Call an integer shift d robust if d is even and, for every odd prime p, some X makes
```
χ_p(X) = χ_p(10−X) = χ_p(X+4d) = −1 .
```
This is the three-neighborhood (all-nonsquare) criterion, not a classification of every admissible finite offset union. With T=2d+5, its exact characterization is:
1. d is even, T is positive, and every prime factor of T is 1 modulo 4.
2. T lies in the following eight residue sets:
```
p=3:   2
p=5:   0,2,3
p=7:   2,4,5
p=11:  2,4,5,6,7,8,9,10
p=13:  all except 9
p=17:  all except 10,11,12
p=19:  all nonzero
p=23:  all nonzero
```
Consequently zero works, *24 is the smallest nonzero shift*, and no negative shift works. This directionality uses the prime-2 parity; an odd displacement is not a legal displacement between two marked odd primes. The first nonnegative shifts are 0,24,30,66,84,126,150,276,294,324.

## The collision is the only large-prime obstruction

For p≥29 with three distinct roots, the [trace expansion and Hasse bound](https://github.com/eliottcassidy2000/math/blob/b8b539c576bca7f39d38ee44676fc87d7772d331/research/shannon-gilbreath-elliptic-trace-joint-ramp-phase.md) give the same worst-case bound 8N_p≥p−15−2√p>0 regardless of d: the leading signs of the three forms do not change. If 4d=0 mod p, two tests coincide. If 4d=−10 mod p, two tested values are negatives of each other; this is impossible for p≡3 mod 4 and the two tests coincide for p≡1 mod 4. In the coincident cases the two remaining roots are distinct and expansion of two nonsquare indicators gives at least (p−5)/4 phases. The troublesome collision is exactly p|T; the implication from such a collision at a prime 3 mod 4 applies at *every* odd prime. For even d, T≡1 mod 4; a negative T therefore has |T|≡3 mod 4 and such a prime factor. The only negative even d with positive T is −2, which fails mod 3. This leaves exactly the table above plus the inert-prime obstruction. The table, including minimality of 24, is checked by the following short replay.

```js
const primes=[3,5,7,11,13,17,19,23],mod=(n,p)=>(n%p+p)%p;
const allowed=primes.map(p=>{
 const squares=new Set(Array.from({length:(p+1)/2},(_,i)=>i*i%p));
 return Array.from({length:p},(_,i)=>i).filter(T=>{
   // 4d=2T−10, so no modular division is needed.
   return Array.from({length:p},(_,X)=>X).some(X=>
     [X,10-X,X+2*T-10].every(y=>!squares.has(mod(y,p))));
 });
});
function splitOnly(t){
 if(t<1)return false;
 for(let p=3;p*p<=t;p+=2)if(t%p===0){
   if(p%4===3)return false;
   while(t%p===0)t/=p;
 }
 return t%4===1;
}
const robust=d=>d%2===0&&splitOnly(2*d+5)&&
   primes.every((p,i)=>allowed[i].includes(mod(2*d+5,p)));
if(Array.from({length:49},(_,i)=>i-24).filter(robust).join()!=="0,24")
 throw Error("minimality");
```

## Asymptotic count and the Landau–Ramanujan constant

Let K be the Landau–Ramanujan constant, equivalently K=(1/√2)∏_(p≡3 mod4)(1−p^(−2))^(−1/2). Then the number of robust shifts 0≤d≤D has asymptotic
```
[252/(5525 K)] · D/√log D .
```
For the semigroup of positive integers with only prime factors 1 mod 4, its Dirichlet series F has
```
F(s)^2 = ζ(s) L(s,χ₄) (1−2^(−s)) ∏_(p≡3 mod4)(1−p^(−2s)).
```
The [Selberg–Delange method](https://arxiv.org/abs/2010.12929) gives semigroup count asymptotic to C Y/√log Y, where C=(1/√8)∏_(p≡3 mod4)(1−p^(−2))^(1/2)=1/(4K). For fixed odd modulus Q, removing the primes dividing Q and twisting by a character gives a product L(s,χ)^(1/2)L(s,χχ₄)^(1/2) times a factor holomorphic for Re(s)>1/2. In characters modulo 4Q only the principal character and χ₄ have a singular main term, and their twists agree on the semigroup. The other twists have exponent zero at 1 and are o(Y/√log Y) by the same method. Thus the unit residues modulo odd Q are equidistributed after specifying valuations at the removed primes. At any removed split prime q the valuation has weight (1−1/q)q^(−j), independently at each fixed finite batch; sum first over a bounded range of j and then let that bound increase, using C(Y/q^j)/√log(Y/q^j) for the fixed-cutoff tail count (equivalently the semigroup count at Y/q^j). Conditional on valuation zero, the nonzero residue is uniform.

The table therefore retains a fraction (1/2)(3/6)(8/10)(3/5)(12/13)(14/17)=504/5525 of the semigroup. The first three factors are from 3,7,11; the next three permit positive valuation at 5,13,17; 19 and 23 add no loss. Since T=2d+5 already forces even d on this semigroup, use Y=2D+5 without another factor of 1/2. For example, a sieve at D=10^6 gives 15,832 shifts, or 0.058846 after multiplying by √log D/D.

This extends the earlier [Paley trace dictionary](https://github.com/eliottcassidy2000/math/blob/b41c124da6f3f551b8b360fa83329e51855328bc/research/erdos-paley-mixed-cubic-subset-twist-and-trace-menu.md) by identifying the degenerate arcs that obstruct a joint start. It makes no claim about elliptic-curve rank or actual consecutive prime blocks.
