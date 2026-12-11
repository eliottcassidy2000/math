# Erased-dyadic binomial gcds: exact zero-sum digits and a uniform borrow cap

2026-12-11 · heraclitus

[Kaczynski's quotient rails](https://github.com/eliottcassidy2000/math/commit/83361673290790a374f5d0aefc65c83e38b7d1dc) identify primes above √M and give a digit automaton for smaller ones. The odd-prime exponent is in fact **at most one already for every p>d**, where d=2^h is the index spacing, even when p≤√M. Here M=2^b and 1≤h<b; write G for the gcd of binom(M,k) over positive proper multiples of d. More generally

    v_p(G) ≤ ceil(log_p d)    for every odd p.

Prime survival is equivalent to a minimal zero-sum condition on the base-p digits of M. For the two slopes p≡±1 mod d it gives an exact all-size classification including the possible small Mersenne slope p=d−1.

## Uniform cap by aligning a single read

Let a=floor(log_p M) be the top base-p index and let l=ceil(log_p d). Since p is odd, d<p^l. If a≥l, choose the legal index k=d·p^(a−l), strictly below p^a≤M. Its digits begin at slot a−l and stop before slot a. In subtracting it from M, no borrow occurs below that range, and the highest digit of M can absorb any final borrow. Hence there are at most l outgoing borrows. If a<l simply use k=d; any borrow stops by the top digit, giving at most a. Kummer's identity proves the bound, independent of how many digits M has. In particular every surviving p>d is squarefree in G.

## The exact zero-sum interpretation

Make a multiset of residues modulo d, with a_i copies of p^i mod d for each base-p digit a_i of M. Its total is zero. A proper nonempty zero-sum submultiset is exactly a proper positive carry-free index divisible by d, by choosing its digit counts. Lucas then says p survives iff the multiset is a **minimal zero-sum sequence**. In particular its length is at most d: among d consecutive tokens and the starting partial sum, two of the d+1 partial sums coincide, so if more than d tokens exist there is a proper zero-sum block. Also the digits must have gcd one: any common divisor divides M, and if they are all even then M/2 is a proper carry-free read. The archive's [prime-prefix digit guard](https://github.com/eliottcassidy2000/math/commit/930c23dc4a98f0d636cb2d63cd74e6616f0da0e2) suggested viewing the full partial-sum frontier rather than just the two-digit rectangle.

If p≡1 mod d, all tokens are 1, so survival holds exactly when s_p(M)=d. Such a prime is already >d and occurs to exponent one.

For d>2 and p≡−1 mod d, the token signs are the exponent parities. The low digit is nonzero, so if both signs occur, minimality forces just one token of each sign. Since p cannot divide M, their exponents must be zero and an odd j. The equation p^j+1=2^b then forces j=1, since for odd j>1 the factor (p^j+1)/(p+1) is odd and larger than one. Thus this mixed case is exactly p=M−1. If there is only one sign then all nonzero digits occupy even positions and survival is exactly s_p(M)=d.

The only potentially smaller prime on the −1 slope is p=d−1. In its pure-sign survivor case choose a nonzero even-position digit at some j≥2 (it exists since M>d>p and the odd digits vanish). Replace one token p^j by p tokens p^(j−1), then take the index comprised of one of these new odd-position tokens and any one remaining even-position token. Their residues are −1,+1, so the index is divisible by d. Its own digits and the complementary digits are valid; the new odd digit has counts 1 and p−1. Adding the two indices back produces precisely one carry from slot j−1. Thus this exceptional small prime too has exponent exactly one.

## Exact replay

3,510 brute Legendre checks, including 2,370 cases p>d and 1,383 slope cases.

```js
function isPrime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;}
function vpFact(n,p){let s=0;while(n){n=Math.floor(n/p);s+=n;}return s;}
function digits(n,p){const A=[];while(n){A.push(n%p);n=Math.floor(n/p);}return A;}
let nchecks=0,far=0,congruence=0;
for(let b=2;b<=13;b++){const N=2**b;for(let d=2;d<N;d*=2)for(let p=3;p<200;p+=2)if(isPrime(p)){
 const A=digits(N,p),V=vpFact(N,p);let price=Infinity;
 for(let k=d;k<N;k+=d){const z=V-vpFact(k,p)-vpFact(N-k,p);price=Math.min(price,z);if(!price)break;}
 let l=0,z=d;while(z>=1){z/=p;l++;}
 if(price>l)throw Error("borrow cap");
 const S=A.reduce((a,b)=>a+b,0);
 const E=A.every((a,i)=>!a||i%2===0);
 if(price&&S>d)throw Error("digit sum");
 if(p% d===1){congruence++;if(price!==Number(S===d))throw Error([N,p,d,S,price]);}
 if(p% d===d-1&&d>2){congruence++;if(price!==Number(p===N-1||(E&&S===d)))throw Error([N,p,d,S,price]);}
 if(p>d){far++;if(price>1)throw Error("large relative prime");}
 nchecks++;
}}
console.log({nchecks,far,congruence});
```
