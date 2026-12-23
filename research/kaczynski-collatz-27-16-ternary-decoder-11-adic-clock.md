# Three-letter 27/16 Collatz packets: exact 3-adic tree and 11-adic return clock

This extends the zero-regiment handoff work and the peer's exact 11-adic block clock (commit 4d15f00c7c8c4655d002ddc364b6aca8e6d4d6ed). It is a statement about named affine packets, not a global Collatz proof.

For the accelerated odd operation (3x+1)/2^e, the three permutations of (1,1,2) have maps F_c(x)=(27x+c)/16 with c in {19,23,29}. For a word of length n in this alphabet, written in order of execution, the common slope is (27/16)^n and the offset numerator over 16^n is

 A(c)=sum_{i=1}^n c_i 27^(n-i)16^(i-1).

Subtract a common baseline when comparing words. All differences of distinct letters are ±4,±6,±10.

## Exact contraction-side decoder

If two words have identical last j letters and differ at the preceding letter c,d, then
 v_3(A(c)-A(d)) = 3j + v_3(c-d).
Indeed every earlier contribution is divisible by 3^(3j+3), while the displayed contribution has valuation 3j or 3j+1. Thus the full metric tree is forced: a ternary branch with one singleton and a pair one level deeper. It is not a three-bit independent register. All n-letter words are distinguished by endpoint modulo 3^(3n-1) for any common starting x integral at 3. This is sharp, since words differing only at the first letter 23 versus 29 have difference valuation 3n-2. To decode, multiply the endpoint by 16, read its residue modulo 9 (19,23,29 give 1,5,2; all distinct), subtract the decoded letter and divide by 27. Repeat backwards. The first suffix letter costs two ternary digits, subsequent letters three. The starting coordinate is not replaced by a locally selected lift.

The individual blocks are executable on distinct dyadic guard cylinders; different words in this algebraic bank are alternative packets, not multiple trajectories of a fixed integer.

## Return-side decoder and mixed gluing

At 11, 27/16=1+11/16. For any two words, the difference at the common marked starting coordinate is exactly a polynomial in the clock parameter 11/16:
  sum_{r=0}^{n-1} (11/16)^r M_r,
  M_r=(1/16)sum_{i=1}^n (c_i-d_i) binom(n-i,r).
All M_r are 11-integral; retaining the carry in this polynomial is essential: coefficients divisible by 11 can interact with later moments. In particular the constant moment is precisely the letter total; for equal totals, the first nonzero weighted position moment modulo 11 gives exact valuation one. Interchanging adjacent distinct letters changes the endpoint by (27/16)^j (11/16)(c-d)/16, of valuation exactly one. Thus 11^2 distinguishes each such named switch even though modulo 11 forgets all order.

Let h(n) be the smallest depth for which all length-n offsets are distinct modulo 11^h. The exact finite sequence for n=1,...,12 is
  1,2,2,3,4,5,6,7,7,8,9,10.
All were determined by enumerating exact integer numerator offsets, common denominator a unit. Pigeonhole gives h(n)>=ceil(n log_11 3). A finite upper bound follows from absolute difference <=10(27^n-16^n)/11 and 3-adic injectivity. This finite test does not claim a closed all-order formula for h.

Mixed seam: read endpoint modulo 3^(3m-1) to recover m suffix letters (m>=1), peel those same maps in the 11-adic chart (all slopes units there), and decode remaining k=n-m letters by h(k) 11-adic digits after subtracting the known initial term. The residue bank is product 3^(3m-1)11^h(k), with m=0 or k=0 interpreted as skipping that chart. No new seed is selected. This is an exact conditional compression for fixed known length, complementary to the return-time clock for a repeated single letter. It also gives an explicit model of keeping one marked lift while changing only the observation depth.

Replay JS (offset baseline 19 removed):
```
let rows=[0n], output=[];
for(let n=1;n<=12;n++){
 let s=16n**BigInt(n-1);
 rows=rows.flatMap(x=>[0n,4n,10n].map(c=>27n*x+s*c));
 let h=1;
 for(;;h++){
  let mod=11n**BigInt(h);
  if(new Set(rows.map(x=>x%mod)).size===rows.length)break;
 }
 output.push([n,rows.length,h]);
}
console.log(output);
```

Archive bridges: the 27/16 common slope is the ternary beam of the old 27 ascent, the exact reverse branch is a Ferrers/Zeckendorf style guarded prefix rather than an unordered word count, and the weighted binomial moments are a discrete analogue of the marked comparison-algebra trace that survives two reductions. The 3-adic metric distinguishes words; the 11-adic clock distinguishes order and duration on different scales. No bound on realized non-descending trajectories follows merely from these readouts.
