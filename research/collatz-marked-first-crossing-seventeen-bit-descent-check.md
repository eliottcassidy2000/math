# A 17-bit marked descent proof for 27, conditional only on its count-and-crossing checks

Merge [the old tournament-size descent packets](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_size_descent_packets_20261209/README.md) with [the marked modular wedge](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/collatz-signed-modular-table-wedge-carry-law.md). A certificate can keep the marked integer and pay the affine bias without recovering the whole ordered parity tail. For 27's 59-step descent, it can keep **17 ordered parity bits**, the **total odd count 37**, and the **first coefficient crossing flag**. The inequality already forces descent at step 59 for every completion consistent with those checks. The total and flag still need to be verified on the same source; they are not consequence of the 17 bits.

## Triangle checks the affine comparison; a pentagon can check the seam

Use the shortcut map T(x)=x/2 for even x and (3x+1)/2 for odd x. Encode an interval by its packet (M,d,b) with output (dn+b)/M and a verified guard n≡−b/d mod M. For the marked input n the basic triangle compares three values: 0, the marked output, and n. Orient the two legs toward increasing heights; actual descent is the edge output<n. In its weighted form multiply both heights by M, so that testing that edge is exactly b<(M−d)n. The third edge closes a difference identity; merely encoding a directed triangle or the tournament size does not check the arithmetic.

To keep the same address across a change of chart, insert two independent lift checks into the triangle: one for the source and one for the output. This produces a five-comparison ledger (not an assertion that a pentagon is a minimum under noiseless access). In the modular-table language use the actual marked product on any two coprime charts and its known common integer range. CRT gives one lift in that range. Without the range, one may shift by the product of the moduli and is no longer certifying the same source. The [three-versus-five physical vote theorem](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/collatz-three-five-product-vote-crop-transition.md) already gives the distinct reading advantage of three or five votes with one or two corrupt products, which should not be conflated with this arithmetic obligation. In Moore geometry C₃ and C₅ still have degree two; Petersen's degree three changes how many independent contacts are available. Increasing polygon length alone never forces a drop.

## The tail inequality that actually pays the bias

Let a k-bit packet have s odd positions i_1<...<i_s (starting at position zero). Assume its coefficient 3^s/2^k is below one and no proper prefix coefficient is below one. Just before the j-th odd step the counts are j−1 and i_j, so
```
i_j ≤ floor(log₂(3^(j−1))).
```
The floor can be computed by the bit length of an integer power of three. Store only the first h ordered parity bits, which have t odds and bias b_h. The unobserved tail then has the universal budget
```
B_h = 3^(s−t)b_h + Σ_(j=t+1..s) 3^(s−j) 2^floor(log₂(3^(j−1))).
```
Indeed this replaces each unknown odd position by its latest coefficient-legal address in the exact affine formula. Those addresses strictly increase. The test B_h < (2^k−3^s)n certifies descent for the actual seed whenever the first-crossing flag, count, and low address are independently valid. No high-lift switch or numerical logarithm is used in the inequality. Before the endpoint no proper prefix descends because its slope is ≥1 and its bias nonnegative.

For n=27, k=59, s=37 and h=17, the first 17 bits have 13 odds and b_h=2,828,479. The resulting bound is 3,399,729,963,397,289,951, strictly below the allowed 3,406,774,853,135,505,375. At h=16 the same upper-bound test does not close. The realized output is 23; the shortened comparison proves it is below 27 without determining that output exactly. The decoder of the earlier order-38 strong tournament can use this comparison instead of retaining the complete residual word, but only if its count and guard checks are supplied from the actual marked orbit.

## Exact replay

```js
function audit(n,K){
 let y=n,p=1n,q=1n,b=0n,o=0,rows=[];
 for(let i=0;i<=K;i++){
  rows.push([o,p,q,b,y]);if(i===K)break;
  if(y%2n){o++;p*=3n;b=3n*b+q;y=(3n*y+1n)/2n;}else y/=2n;
  q*=2n;
 }
 const [s,d,M,,out]=rows.at(-1);
 if(d>=M||rows.slice(0,-1).some(([,p,q])=>p<q))throw Error("coefficient guard");
 const lim=(M-d)*n;
 const B=h=>{const [o,,,b]=rows[h];let v=3n**BigInt(s-o)*b;
  for(let j=o+1;j<=s;j++)v+=3n**BigInt(s-j)*(1n<<BigInt((3n**BigInt(j-1)).toString(2).length-1));
  return v;
 };
 return [s,rows[17][0],rows[17][3],B(17),lim,out,B(16)>=lim].map(String).join();
}
if(audit(27n,59)!=="37,13,2828479,3399729963397289951,3406774853135505375,23,true")throw Error("descent");
```

The remaining proof problem is generating one certified crossing for every stabilized positive integer (and, when the inequality is tight, paying the remaining bias). The packet can be composed recursively once it points to a smaller seed, but larger tournaments or denser local checks do not guarantee that the crossing is ever found. This is an exact certificate and compression theorem, not a universal Collatz proof.
