# Seven matched gap moments: an all-prime witness at the sharp width 18

```
A: 2, 3, 911, 1249, 1327, 2381, 3089, 3163, 4051, 5279, 6703, 8011, 10499, 12157, 16033, 17123, 19471, 19819
B: 2, 3, 911, 1249, 1327, 2381, 3089, 3163, 4051, 5281, 6689, 8053, 10429, 12227, 15991, 17137, 19469, 19819
```
Apices: 1 and 3. Both rows begin with the actual primes 2,3; the next listed prime is 911, so both rows skip primes. Every entry is prime (trial division), every comparison sign including ties agrees, and every parity agrees. Their common indexed full-gap moments of orders 0–7 are
```
19817, 205654, 2434310, 30490066, 395462702, 5260482514, 71368038590, 983891609506
```

Their top difference B−A at zero-based indices 9–16 is
```
(2, -14, 42, -70, 70, -42, 14, -2)
```
with all other entries unchanged. Taking the forward difference gives, up to an overall convention on sign and starting index, twice the coefficients of (1−X)^8. Hence moments 0 through 7 cancel. This is exactly the shift indicated by the [parity width theorem](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) at m=7, n=18: the path parity test reads binom(24,16), which is odd. At widths below 18 the data fix the apex mod 4, so the displayed all-prime pair attains the minimum possible width.

To find it, grow both prime rows together, pruning a proposed appended pair as soon as its newly exposed right-edge comparisons differ. The stencil fixes the difference at each position. Once equal comparison signs hold up through the two penultimate entries, invert the first right-edge fold chain backward from apex 1 or 3; only keep common prime terminals with the requisite second apex and matching new signs. The above hit came after 11 sign-compatible penultimate pairs and 1,136 prime-terminal tests. The displayed sequences and exact proof of minimal width do not depend on the search.

## Short independent verifier

```js
const A = [2,3,911,1249,1327,2381,3089,3163,4051,5279,6703,8011,10499,12157,16033,17123,19471,19819];
const B = [2,3,911,1249,1327,2381,3089,3163,4051,5281,6689,8053,10429,12227,15991,17137,19469,19819];
function check(row){
  for(const x of row) for(let d=2;d*d<=x;d++) if(x%d===0) throw Error("composite");
  let signs=[],parity=[row.map(x=>x&1).join("")],moment=[];
  for(let t=0;row.length>1;t++){
    const ds=row.slice(1).map((x,i)=>x-row[i]);
    signs.push(ds.map(Math.sign).join(","));
    row=ds.map(Math.abs);
    if(t===0) for(let j=0;j<=7;j++)
      moment.push(row.reduce((a,x,i)=>a+BigInt(x)*BigInt(i)**BigInt(j),0n).toString());
    parity.push(row.map(x=>x&1).join(""));
  }
  return {apex:row[0], payload:JSON.stringify([signs,parity,moment])};
}
const a=check(A), b=check(B);
if(a.apex!==1||b.apex!==3||a.payload!==b.payload) throw Error("failed alias");
```

## An admissible ray from the same witness

Take P=(2,3,3,…,3), V=A−P, and M=223092870, the product of primes through 23. Add t M V to both top rows, for any nonnegative integer t. Both retain 2,3, retain a common endpoint, and preserve the moments and comparisons with the same apices.

For the comparison assertion, propagate P **linearly on the signed sheet of the witness**, rather than taking absolute differences. After each positive depth it is supported only in the leading cell and has value +1 or −1 there. The terminal value on this particular sheet is +1 (multiply the left-path signed factors). Every A leading entry is odd and positive after the first step because the top parity is 0,1,…,1. Thus the linearly propagated V=A−P is nonnegative at every lower cell. It is zero wherever the sheet specifies a tie; ties cannot be on the positive leading column. It has terminal value zero. Adding a nonnegative multiple of V to either row preserves each strict sign and each tie by linear propagation. The identical perturbation also leaves the row difference intact and is even.

There are at most 24 different moving affine prime forms: 16 moving positions, plus 8 altered counterparts. At primes at most 24 each stays at its prime base residue, which is nonzero since the entries that move are all greater than 24. At a prime greater than 24 each form excludes at most one residue, unless its slope and intercept are both zero; this exception cannot occur. Indeed for a base A entry the slope before scaling is A_i−3, coprime to A_i, and for a B entry a common factor would divide B_i−A_i+3, whose absolute value is at most 73 while B_i≥911 is prime. Therefore the family is admissible. Dickson's conjecture gives infinitely many all-prime rows on the ray; the explicit t=0 witness is unconditional. Neither row becomes consecutive.
