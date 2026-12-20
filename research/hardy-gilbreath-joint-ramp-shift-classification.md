# Exactly which marked shifts pass the joint ramp wheel

[Shannon's Paley/elliptic joint ramp](https://github.com/eliottcassidy2000/math/blob/b8b539c576bca7f39d38ee44676fc87d7772d331/research/shannon-gilbreath-elliptic-trace-joint-ramp-phase.md) uses the even displacement 24 between the centers. For a nonnegative displacement 2k in the same direction, the robust local test is
```
χ(X) = χ(10−X) = χ(X+8k) = −1 .
```
It passes **at every odd prime** exactly when both of the following hold:
1. k passes the finite residue gates at primes through 23 listed below.
2. 4k+5 has no prime factor congruent to 3 modulo 4.

This classifies the robust square-class test, not all possible finite ramp shifts when a ramp fails to fill its residue image. Displacements 24 and 30 are the first two positive choices. The classification also proves that infinitely many positive displacements work.

## The marked graph and the two collisions

At p≡3 mod4, with arc a→b when χ(b−a)=1, the new vertex X must point to 0 and −8k, while 10 points to X. When 0 and −8k collide, two matching requests collapse to one. When 10 and −8k collide, the two requests point in opposite directions on the very same pair, so no Paley vertex can satisfy them. The latter collision is precisely p dividing 4k+5. For p≡1 mod4 the same collision has no contradiction, since changing sign preserves square class there.

For p≥29 with all three roots distinct, use the expansion from Shannon's source for the cubic X(10−X)(X+8k). Pair sums have total −1−2χ(−1), and at most 12 is subtracted to exclude the roots. Hasse's inequality gives 8N≥p−15−2√p>0 uniformly in k. If −8k=0 modulo p, only the two conditions on X and 10−X remain. The usual quadratic count (p−2+2χ(10)−χ(−1))/4 is positive. If −8k=10 modulo p and p≡1 mod4, exactly the same two conditions remain. If p≡3 mod4, their contradiction was just proved. All smaller odd primes are covered directly by the table.

## Exact small gates

```
 3: 0
 5: 0,2,3
 7: 0,1,5
11: 0,1,2,3,4,6,8,9
13: 0,2,3,4,5,6,7,8,9,10,11,12
17: 0,1,2,3,4,5,7,8,9,11,12,13,15,16
19: 0,1,2,3,4,5,6,7,8,9,10,11,12,14,15,16,17,18
23: 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,17,18,19,20,21,22
```

For infinitude, preserve k≡12 modulo W=111546435, the product of these eight primes. Then 4k+5≡53 modulo 446185740, a reduced progression, so taking 4k+5 prime gives infinitely many k by Dirichlet. These primes are 1 mod 4 and satisfy the required factor condition. This supplies infinitely many displacements for the same local template argument, not simultaneous prime occurrences of the templates.

```js
const ps=[3,5,7,11,13,17,19,23];
function pass(p,k){
 const sq=new Set(Array.from({length:p},(_,x)=>x*x%p));
 const mod=x=>(x%p+p)%p;
 return Array.from({length:p},(_,x)=>x).some(
    x=>!sq.has(x)&&!sq.has(mod(10-x))&&!sq.has(mod(x+8*k)));
}
function inert(a){
 for(let p=3;p*p<=a;p+=2){
   if(a%p)continue;
   if(p%4===3)return true;
   do{a/=p}while(a%p===0);
 }
 return a%4===3;
}
const ok=k=>ps.every(p=>pass(p,k))&&!inert(4*k+5);
const first=Array.from({length:16},(_,i)=>i+1).filter(ok);
if(String(first.slice(0,2))!=="12,15")throw Error(first);
for(const [p,allowed] of [[3,[0]],[5,[0,2,3]],[7,[0,1,5]],[11,[0,1,2,3,4,6,8,9]],[13,[0,2,3,4,5,6,7,8,9,10,11,12]],[17,[0,1,2,3,4,5,7,8,9,11,12,13,15,16]],[19,[0,1,2,3,4,5,6,7,8,9,10,11,12,14,15,16,17,18]],[23,[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,17,18,19,20,21,22]]]){
 if(String(Array.from({length:p},(_,k)=>k).filter(k=>pass(p,k)))!==String(allowed))throw Error(p);
}
```

The lesson for the marked tournament dictionary is not a rank claim: one degeneration is transparent to the filter while the other annihilates it. An unlabeled triangle count would not retain that distinction.
