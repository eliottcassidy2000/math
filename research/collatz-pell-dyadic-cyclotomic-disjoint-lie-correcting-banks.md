# Infinitely many disjoint dyadic Pell relay banks

This extends the [order-q and order-2q backup banks](https://github.com/eliottcassidy2000/math/blob/0288506fa64f4150f20972fe9ba019acf78fcb3c/research/collatz-pell-two-disjoint-universal-raw-relay-banks.md) for the length-32 square-join family. Every odd prime target q≥37643 has arbitrarily many mutually disjoint banks, using at most two unshifted raw seed prime-power reads each. A bank with index r≥2 recovers the whole exponent modulo 2^(r−1)q, not just the q digit. In particular the exponent parity, hence the branch on the old marked board, need not be supplied. Three guaranteed banks use r=2,3,4, yielding at most six reads that correct one false whole report. There is no claim of optimality or a small prime ceiling.

## The banks

Let U=5+2√6, α=6+√6, U^j=A_j+D_j√6, and put w=2^(r−2), N=wq. The reciprocal integer

    W_r = A_N/A_w = U^(-(N−w)) Φ_(2^r q)(U)

is an integer: divide U^(2N)+1 by U^(2w)+1 and normalize, obtaining a reciprocal Laurent polynomial with integral coefficients (symmetric terms U^i+U^-i are integral). It is positive and larger than U^(N−w)/2.

It is odd since A_N and A_w are both odd. At 3, reduction sends U to −1, and the quotient of powers is a unit for q≥37643. For an odd unramified divisor p≠q, if U^(2w)+1 were zero in a residue field, the divided polynomial there would be q times a sign, a contradiction. Thus U^(2N)=−1 but U^(2w)≠−1; its exact order is 4N=2^r q. The same relation U^(2N)=−1 holds modulo each full prime power p^a dividing W_r. In characteristic q the divided polynomial is (U^(2w)+1)^(q−1); q can occur only when U has exact order 2^r modulo q. There is at most one such r. In fact r=2,3,4 are all safe since A_w=5,49,4801 respectively. For r with q excluded, neither 5 nor the fixed denominator prime P=14755320499 can appear: their orders are 4 and P−1=2·3·1523·1614721. Thus the raw seed read is an invertible affine change of X² modulo each selected full prime power, with X+Y√6=αU^e. Distinct banks have no common primes, by their distinct unit orders.

## What a raw collision can hide

The overall sign drops out of X², so the natural address is e modulo 2N. Suppose two distinct such addresses collide at B modulo p^a. Modulo p, the norm relation X²−6Y²=30 gives equality of both coordinate squares. Neither coordinate can be zero: in that case the two reduced states would be equal up to overall sign, already forcing the same address modulo 2N by the exact order. Both coordinates are therefore units. Each equality of squares lifts to a sign equality modulo p^a. Equal signs again force equal addresses, and opposite signs imply

    U^(e+f) = ±(7−2√6)/5  (mod p^a).

If a fold exists it has a unique center e+f mod 2N: the two signs differ by the half-period, already removed from the address. An injective prime-power factor suffices; otherwise two different centers suffice.

## Why every same-center conspiracy fails

Take a common center c with |c|≤N and β=7+2√6. It would force W_r to divide I_c=[√6](βU^c). The coefficient is nonzero: if it were zero, the norm would give βU^c=±5, contrary to U^c being integral.

The real bound is |I_c|<3U^|c|. For the second bound use j=N−|c| and write a+b√6=βU^(-j) for c≥0 or βU^j for c<0. Then I_c≡±aD_N mod W_r, since A_N≡0. Also D_N is a unit mod W_r by the norm identity. The integer a is positive and at most 7U^j (bound its two positive real embeddings). Consequently

    gcd(W_r,I_c) < sqrt(21) U^(N/2) < W_r.

For the last inequality use W_r>U^(N−w)/2 and U^(N/2−w)=U^(w(q/2−1))>2sqrt(21), already for q≥7. This proves existence of a system of at most two full prime-power factors for each admissible r.

## Faults and higher binary address

Use r=2,3,4 to recover (e mod q, e mod 2) independently three times. More generally pick 2t+s+1 admissible r≥max(2,k+1) to recover (e mod q, e mod 2^k) from at most 2(2t+s+1) reads despite t wrong whole reports and s flagged erasures. Each faulty report damages at most one bank; discard erased or undecodable banks and use the unique valid target with the largest number of bank votes. Equivalently, any two distinct targets differ on at least one read in each bank. This is unconditional and does not require an abc radical estimate, a marked sign, or altered seeds. It is a decoding statement for the genuine square-join family, not a Collatz descent theorem.

## Exact finite checks of the obstruction

For q in {7,11,13,19,23,29,31,41,71,101} and r=2..5, the following checks all centered exponents, includes the q=7,r=3 bad-characteristic example, and uses no numerical approximations. It tests the integer obstruction, not factorization of the large banks.

```js
const mul=([a,b],[c,d])=>[a*c+6n*b*d,a*d+b*c];
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const U=[[1n,0n]];
for(let j=1;j<=900;j++)U.push(mul(U[j-1],[5n,2n]));
for(const q of [7,11,13,19,23,29,31,41,71,101]) {
  let bad=0;
  for(let r=2;r<=5;r++) {
    const w=2**(r-2), N=w*q, W=U[N][0]/U[w][0];
    if(W*U[w][0]!==U[N][0])throw Error("integrality");
    if(W%BigInt(q)===0n)bad++;
    for(let c=-N;c<=N;c++){
      const [a,b]=U[Math.abs(c)];
      if(gcd(W,2n*a+(c<0?-7n:7n)*b)>=W)throw Error("common fold");
    }
  }
  if(bad>1 || (q===7&&bad!==1))throw Error("bad characteristic");
}
```
