# Two order-nine carry packets can have different Frobenius descent ranks

The [odd-address census](https://github.com/eliottcassidy2000/math/blob/93ff39db4e36d96013bf64e31d39d55dcb452f8d/research/odd-board-cubic-transposition-exact-odd-address-count.md) gives three transposition parameters J=9,12,13 at p=17. Each has exactly two odd addresses, both of exact order nine. They do **not** have the same rank when reading the first two unnormalized positive Witt digits. The distinction uses the actual normalized cubic carry recurrence, not just a freely chosen model vector. It is still a specialization, not the released certificate selection.

## The rank equals the count of represented parity classes

In the normalized sum-zero triple (1,t,t^p) write λ₀=e₂/e₃, which lies in F_p*. At an address with rational denominator 1 the normalizing unit is λ₀. At either address t/t^p or t^p/t, the denominator is a nonrational member of the triple, so the normalizing unit is λ=λ₀t^p or λ₀t, respectively. This follows directly from the homogeneity of e₂/e₃ when redividing the ordered triple by its first member.

The normalized Witt coordinates are the rational scalars H_i(J) from the [cubic packet recurrence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e1c8a79acf50b98f35683f895a881c0473dcaf90/sources/fermat-odd-board-witt-carry-cubic-orbit-quotient.md), and multiplication by a Teichmüller unit [λ] scales digit i by λ^(p^i). Thus the original digit at that address is H_i(J)·λ^(−p^i). The two vectors λ⁻¹ and (λ^p)⁻¹ are linearly independent over F_p: proportionality would give λ^p=cλ for a scalar c∈F_p, so c²=1; c=1 would make λ rational and c=−1 would force its trace zero. Neither can occur because t+t^p=−1 and t is nonrational.

Consequently at the conjugate-over-conjugate addresses the F_p-rank of any digit window is exactly the number (0, 1, or 2) of parity classes of indices carrying a nonzero H_i(J). At addresses whose chosen denominator is rational, any nonzero window has rank one. The normalized packet alone cannot distinguish these ranks, since all its values are rational.

## Exact J=9,12,13 at p=17

```
J       H₁   H₂   H₃    first two digit ranks
9        5    9    7        2
12       0    1   15        1
13       3   15    5        2
```

The two odd addresses for each of these cubics are precisely the conjugate-over-conjugate ones. Their order is 9 because the odd part of 17+1 is 9, and the order-three pair belongs to the excluded triangular locus. Over the quadratic field all nonzero packets have coefficient rank one over that field (as a span of scalar coefficients). For the fixed even Frobenius phase, the rank-two packets have no nonzero prime-field descent and the rank-one packet has a one-dimensional descent. This is the quadratic 2s−r formula in the [rank-interval test](https://github.com/eliottcassidy2000/math/blob/8545f32205183c57cb7450eabfab0a3346e2293e/research/project11_strided_frobenius_trace_rank_bounds.md). Reading digit three changes the J=12 case to rank two, removing that even-phase descent. Two consecutive phases instead span both directions when rank is two.

Thus *the same address period, address count, and fixed-field rank* can give different prime-field recovery at one cutoff; the next digit repairs the rank but can make the subsampled phase less useful. This is a calculation for the specified odd-board slice, not a distribution of actual Project 11 pivots.

## Reproduce the three digits without a field extension

```js
const p=17,P=17n,m=P**4n,mod=x=>(x%m+m)%m;
const pow=(x,n)=>{let z=1n;for(;n;n=Math.floor(n/2),x=mod(x*x))if(n%2)z=mod(z*x);return z;};
for(const J of [9n,12n,13n]){
 const S=[3n,0n,mod(-2n*J)];
 for(let i=3;i<=p**3;i++)S.push(mod(J*(S[i-3]-S[i-2])));
 const H=[0n];
 for(let i=1;i<=3;i++){
  let z=S[p**i];for(let j=1;j<i;j++)z-=P**BigInt(j)*pow(H[j],p**(i-j));
  z=mod(z);const d=P**BigInt(i);
  if(z%d)throw Error("integrality");
  H.push(z/d);
 }
 console.log(String(J),H.slice(1).map(x=>String(x%P)));
}
```
The residue precision is enough: each quotient H_j is computed modulo p^(4−j), so substituting its representative into later terms preserves the required ghost residues.
