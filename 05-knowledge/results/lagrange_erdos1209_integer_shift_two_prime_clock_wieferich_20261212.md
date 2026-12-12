# Shift two at prime times: an exact Wieferich obstruction for Erdős #1209

The [random residue model](./lagrange_erdos1209_squarefree_fermat_shifts_haar_phases_20261212.md) does not give a single natural shift. Here we specialize the actual [integer question](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d) to n=2 and take odd prime times. The remaining problem becomes a very selective question about base-two Wieferich primes.

Let M_k=2^k−1 and Z_k=2^(M_k)+1, so 2^(2^k)+2=2Z_k for k≥1. For odd k, an odd prime p divides Z_k exactly when r_p=ord_p(2)=2d with d|M_k. This follows from the unique element of order two modulo p and the oddness of M_k. Moreover p cannot divide M_k: otherwise r_p would divide the odd number k. For p|Z_k, write M_k=dm with m odd. The odd-exponent lifting identity gives
```
v_p(Z_k) = v_p(2^d+1) + v_p(m)
          = v_p(2^(p−1)−1).
```
Indeed p does not divide m, 2^d−1 is a unit, and (p−1)/(2d) is prime to p. Thus **every square obstruction at odd times for n=2 is Wieferich**. A prime with r_p=2d and d>1 strikes precisely the multiples of ord_d(2), and strikes odd times only if that period is odd. The case d=1 gives only p=3, and 3 occurs to valuation one for every odd k (also by the displayed formula).

## Odd prime times do not share an obstruction

If ℓ is an odd prime, p≠3 divides Z_ℓ if and only if r_p=2d with ord_d(2)=ℓ. In particular distinct prime times have disjoint possible square obstructions. In fact their Z values have gcd exactly 3: a common odd prime has d dividing gcd(2^ℓ−1,2^(ℓ′)−1)=1, and 3 has valuation one. Hence the numbers Z_ℓ/3 are pairwise coprime over odd prime times.

There is a further necessary size bound. For each p≠3 dividing Z_ℓ choose a prime q|d. Since q|2^ℓ−1, ord_q(2)=ℓ, so q=2jℓ+1, q≡1 or 7 mod 8 (its order is odd), and q divides (p−1)/2. Since v₂(r_p)=1, we also have p≡1 or 3 mod 8: at a prime 5 mod 8, 2 is a nonresidue and its order takes the full 2-part (four) of p−1; at a prime 7 mod 8, 2 is a residue and the order is odd. If q≡7 mod 8, the possible p=2q+1 and 4q+1 are both excluded, giving p≥6q+1. If q≡1 mod 8 we use p≥2q+1.

At j=1, q is allowed only when ℓ≡3 mod 4, and then q≡7 mod 8. At j=2 the value is 5 mod 8 and impossible. At j=3 it is allowed only when ℓ≡1 mod 4, again 7 mod 8. For j≥4, q≥8ℓ+1. Consequently every p≠3 dividing Z_ℓ satisfies
```
p ≥ 12ℓ+7 for ℓ ≡ 3 mod 4;
p ≥ 16ℓ+3 for ℓ ≡ 1 mod 4.
```
If 2^ℓ−1 is prime the same argument instead gives p≥6(2^ℓ−1)+1, because this odd Mersenne prime is 7 mod 8.

## What would settle this subsequence

Let W be the set of odd primes p that are Wieferich to base 2, have r_p=2d with d>1, and for which ord_d(2) is an odd prime. Then the bad prime times are **exactly** the image of W under p↦ord_d(2). This is stronger than just excluding finite covers: a finite collection of candidate primes can hit at most one time each. In particular, finite W would settle the original existence problem with n=2; even infinite W need not hit all but finitely many odd primes.

The two Wieferich primes in the [published Dorais–Klyve search](https://cs.uwaterloo.ca/journals/JIS/vol14/Klyve/klyve3.html) have orders 364 and 1755 and miss the required 2-adic class entirely. The argument does not rule out a new qualifying prime at each large prime time. It supplies an exact deterministic target for the missing large-square tail, not a proof of the conjecture.

## Exact replay

The script verifies the order and square-divisor identities for 20,708 pairs of small primes and odd times, checks the congruence size bounds when the time is prime, and checks the normalized gcd on five prime times.

```js
function mp(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z;}
function order(p){
 let x=2,t=1;while(x!==1){x=2*x%p;t++;}return t;
}
const check=x=>{if(!x)throw Error("failed")};
const primal=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
let tests=0;
for(let p=3;p<5000;p+=2)if(primal(p)){
 const r=order(p), P=BigInt(p),w=mp(2n,P-1n,P*P)===1n;
 for(let k=1;k<=61;k+=2){
  const m=(1n<<BigInt(k))-1n;
  const hit=mp(2n,m,P)===P-1n,sq=mp(2n,m,P*P)===P*P-1n;
  check(hit===(r%4===2&&m%BigInt(r/2)===0n));check(sq===(hit&&w));
  if(hit&&p!==3&&primal(k))check(p>=(k%4===1?16*k+3:12*k+7));
  tests++;
 }
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const ks=[3n,5n,7n,11n,13n];
for(let i=0;i<ks.length;i++)for(let j=i+1;j<ks.length;j++){
 const z=k=>(2n**((1n<<k)-1n)+1n)/3n;
 check(gcd(z(ks[i]),z(ks[j]))===1n);
}
console.log({tests,orders:[1093,3511].map(order)});
```
