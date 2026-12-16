# Arbitrarily many disjoint raw Pell relay banks

Euler's [two disjoint banks](https://github.com/eliottcassidy2000/math/blob/0288506fa64f4150f20972fe9ba019acf78fcb3c/research/collatz-pell-two-disjoint-universal-raw-relay-banks.md) use unit orders q and 2q. There is an unconditional third bank of order 4q, and in fact one for every order **2^(j+2)q**, j≥0, after fixing enough dyadic exponent digits for the finitely many banks being used. Each bank takes at most two unshifted prime-power reads. In particular **six unshifted reads suffice to correct one arbitrary wrong report** on the fixed-branch q digit. For six reads, the third bank only needs the already-available exponent mod 4. This is an upper bound, not a claim that six is always optimal.

## Build and separate the banks

Write U=5+2√6, Z=6+√6, U^n=A_n+D_n√6. Let r=2^j, N=rq and
```
T_j = (A_N/A_r) / q^[q divides A_r].
```
The bracket is 0 or 1. The quotient A_N/A_r is integral, since the qth Chebyshev polynomial is odd. Equivalently, with W=U^r, this quotient is W^(1−q)(W^(2q)+1)/(W²+1). If p divides A_r, then W²=−1 mod p and the polynomial quotient reduces to q times a unit: each of its q terms is 1 after the signs cancel. Thus a common prime divisor can only be q. If q divides A_r, put z=W²+1, divisible by q. The expansion of ((−1+z)^q+1)/z is q mod q² since q≥7. Thus the rational integer A_N/A_r has q-adic valuation exactly one. If q does not divide A_r, Frobenius gives A_N≡A_r^q mod q, so q cannot divide the quotient. This proves that T_j is an integer, coprime to A_r and q.

The numbers A_n are odd and are ±1 mod 3. For each p^a exactly dividing T_j, U^N is purely imaginary modulo p^a, with unit imaginary coefficient by the norm-one identity. Hence U^(2N)=−1 and U^(4N)=1. Modulo p the only possible orders are 4r or 4rq (r is a power of two). The former would give W²=−1, or p|A_r, which is excluded. Therefore the order is exactly 4rq both modulo p and modulo p^a. Distinct banks use disjoint primes, including disjointness from Euler's orders q and 2q. They also avoid the bad primes 2, 3, 5 and the fixed seed denominator 14755320499: 5 has order 4, and the denominator has order 2·3·1523·1614721, which has 2-adic valuation one.

## Every one of these banks separates with at most two reads

Fix the exponent e modulo 4r. This only refines its dyadic phase and does not remove any of the q exponent classes available on the genuine fixed-rung Collatz witness. Inside that coset, common sign cannot identify two distinct phases, since it shifts e by 2rq, not a multiple of 4r.

As in the previous banks, a collision of two distinct phases modulo p^a cannot have a zero coordinate modulo p: at a zero coordinate the only sign choices are the same state and the common negative, both excluded for different phases in this coset. For unit coordinates, equal squared X (and hence equal squared Y by the norm) implies one exact choice of signs modulo p^a, so a collision must be signed conjugation. In particular U^(e+f)=±(7−2√6)/5. There is at most one reflection center e+f mod q at a given read, since any two such exponents differ by a sign shift or a quantity divisible by 4rq. Thus if no read is injective and no two reads work, all reads share a reflection center c mod q.

That common center and the fixed dyadic sum determine an exponent class mod 4rq. Take its representative c0 modulo 2N in [−N,N]. Changing it by 2N only changes sign. The condition at every p^a dividing T_j is that (7+2√6)U^c0 have zero imaginary coefficient. If |c0|≤N/2, keep it; otherwise replace it by c0±N to obtain c1 of absolute value ≤N/2. Since U^N is pure imaginary with unit coefficient throughout the bank, this operation changes the divisibility condition from the imaginary coefficient to the real coefficient. The choice is made globally, not separately at each prime. The resulting single coefficient of (7+2√6)U^c1 must therefore be divisible by T_j.

Neither coefficient can vanish: the norm is 25, so a pure imaginary result is impossible, and a real result would force U^c1=±(7−2√6)/5, not an element of Z[√6]. Both coefficients have magnitude at most 7U^(N/2), by the two real embeddings. But
```
T_j ≥ U^(r(q−1))/(2q) > 7U^(N/2)
```
for q≥7, r≥1 (already U^(q/2−1)>14q at q=7 and grows faster). In particular T_j>1. This is a contradiction. Each bank thus has one injective read or two different reflection centers, exactly as in the previous two orders.

## Fault budget and scope

For any t wrong reports and s flagged erasures use 2t+s+1 disjoint banks, with their phases fixed together; at most 2(2t+s+1) reports suffice. Two distinct digit states differ in at least one coordinate in each bank, so the combined distance is at least 2t+s+1. This proves correction, not just detection. For t=1,s=0 use the original orders q and 2q plus r=1 here.

The reads are unshifted raw seed addresses at finite prime powers. The construction does not guarantee residue-field precision alone, identify the branch, or move the actual starting point. Fixing finitely many dyadic digits is compatible with taking sufficiently large representatives on the original 32-step witness family; no new Collatz descent claim follows.

## Finite transport replay

```js
const g=(a,b)=>{for(;b;)[a,b]=[b,a%b];return a<0n?-a:a;};
const norm=(x,p)=>(x%p+p)%p;
function at(j){let a=1n,b=0n;for(let i=0;i<Math.abs(j);i++)[a,b]=[5n*a+12n*b,2n*a+5n*b];return[a,j<0?-b:b];}
for(const q of [7,11,13,17,19,23,41])for(const r of [1,2,4,8]){
 const N=r*q,[A,D]=at(N),W=at(r)[0],Q=BigInt(q);
 if(A%W)throw Error("integrality");
 const T=A/W/(W%Q===0n?Q:1n);
 if(T<=1n||g(T,W*Q*30n)!==1n||A%T||g(D,T)!==1n)throw Error("bank");
 for(let c=0;c<q;c++){
  let e=c;while(e%(4*r)!==2)e+=q;
  e%=2*N;if(e>N)e-=2*N;
  let j=e,kind=1;if(2*Math.abs(e)>N){j=e>0?e-N:e+N;kind=0;}
  const [a,b]=at(j),coeff=kind?2n*a+7n*b:7n*a+12n*b;
  const [v,w]=at(e),orig=2n*v+7n*w;
  if((coeff%T===0n)!==(orig%T===0n)||!coeff||coeff>=T||coeff<=-T)throw Error("transport");
 }
}
```
