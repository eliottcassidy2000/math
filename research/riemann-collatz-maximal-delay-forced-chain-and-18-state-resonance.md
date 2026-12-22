# The maximal-delay automatic Collatz chain is rigid, but its two/three census breaks at 18

Status **proved** for all m>=6 normalized MSB-first DFAO positive integer Collatz tapes with first entry into {1,2} at the maximal allowed time N=2^(m-2). This is not a statement about all automatic tapes. It extends the eight-state periodic-tail census (701 positive seeds, 3 with maximal delay) shared in the seminar and the [sharp odd/nondyadic envelopes](https://github.com/eliottcassidy2000/math/blob/4b1cc9e605c6f41660f67b6bb2ee9950ef386657/research/riemann-collatz-automatic-sharp-odd-and-nondyadic-seed-envelope.md).

**Result.** Every maximal-delay machine for m>=6 has one forced transition chain. Its only free data are outputs on the contiguous binary-length blocks [2^(l-1),2^l-1], l=1,...,m-3, and the single address 0. Exact block inversion gives every source. For 6<=m<=17, there are exactly 3 sources at even m and 2 at odd m. At m=18, the count first rises to 5. A four-odd-step block gives two additional sources, (2^65537-1040)/81 and (2^65537-1202)/243. The four-odd block reappears at every m=18 mod18, so a permanent two/three alternating-count rule is false.

## Forced transitions

Put c=m-3. The last exceptional address N-1 is the all-ones word of length c+1 (the first entry is at x_N=2). The last-deviation state-budget proof forces distinct transient states s_i for the proper nonempty prefixes 1^i, i=1,...,c, as well as the initial state I and two persistent states A_0,A_1. These exhaust the m states. The eventual tape outputs parity of the address because p_N=0. Each persistent state therefore has output equal to its label and each digit b sends either persistent state to A_b.

The 1-transitions along the path s_1,...,s_c,A_0 are prescribed, with the final A_0 forced by the wrong bit at N-1. Every 0-transition from s_i must go forward to s_j with j>i or to one of the persistent states: going to an earlier transient state creates a pumpable cycle. The last 0-transition must go to A_0, since x_N=2 implies x_(N-1)=4 and at N-2 the odd inverse (8-1)/3 is not integral, so p_(N-2)=0.

Suppose a 0-transition skips a chain state. Choose the largest index l<c where this occurs, and put k=c-l. In the descending address order, the first block affected by this skip is the length-2^k block following the all-ones prefix 1^l then 0. Its top address is N-1-2^k. All higher addresses have zero bit: they first take the final 1 at that prefix, then all later chain edges have no skips. Thus the inverse walk starts that affected block at y=2^(2^k+1). Within it the skip has reached a persistent state before the final digit, so the outputs in descending order are 1,0,1,0,... . One pair of reverse steps is y -> (4y-2)/3, affine fixed point 2. Executing r pairs requires 3^r | y-2. But v3(y-2)=v3(2^(2^k)-1)=1, by factoring the successive powers of 2 (or LTE). Consequently k>=2 is impossible because the block requires at least two pairs.

The exceptional k=1 would skip at s_(c-1). In descending order the top four bits are 0,0,1,0 and take x_N=2 to 10. The next bit, at N-5, cannot be odd (10=1 mod3). As c>=3 this forces the 0-transition from s_(c-2) to go to s_(c-1): any skip instead reaches the persistent phase before the final 1 and outputs one. Now the next two bits N-5,N-6 are both zero, taking 10 to 40. At N-7 the earlier assumed 0-skip at s_(c-1) forces one. This is impossible since 40=1 mod3. Hence no skip exists, and every 0-transition agrees with its 1-transition on the transient chain. This proof also explains why smaller budgets m=4,5 need separate treatment.

## Exact block compiler

The transient outputs are now constant on every binary length block. For the upper half [N/2,N-1], both digits have already reached A_0 (directly from s_c), so its output is identically zero. Start reverse iteration at x_(N/2)=2^(N/2+1). Descend the blocks l=c,...,1 with B=2^(l-1). Choose 0 or 1 for the whole block. The exact maps from right height y to left height are

    zero: 2^B y,
    one:  2^B (y+1)/3^B - 1, legal iff 3^B divides y+1.

The latter follows by iterating (2y-1)/3 in the shifted variable y+1. The divisibility implies legality at every intermediate odd inverse. Finally choose even or legal odd inverse for address zero. Every surviving seed is positive for the upper block sizes: in the odd branch, y+1>=3^B and the resulting x>=2^B-1>=1. The right endpoint and forced final two zero bits guarantee first entry is at N, not earlier. Conversely every choice yields a normalized m-state DFAO with exactly these chain outputs. This is a full census reduction, from whole machine enumeration to a single integer block recurrence.

## The 18-state resonance

If l>=2 is the highest block with output one, its entering y is 2^(N+1-2^l). With a=N+1-2^l odd, v3(y+1)=1+v3(a), hence the block is legal iff

    2^(m-2) = 2^l - 1 (mod 3^(2^(l-1)-1)).

Even l is impossible modulo 3. For odd l>=5 and m<=18, the required valuation is >=15 while a<2^16+1<3^11. For l=3 the modulus is 27 and the right side is 7. Since 2 has order 18 modulo 27 and 2^16=7 mod27, this is equivalent to m=18 mod18. No earlier m>=6 qualifies. At m=18, N=65536 and a=N-7, v3(a)=4. Thus the length-four block at addresses 4,5,6,7 is legal and produces x_4=16*(2^(N-7)+1)/81-1, with v3(x_4+1)=1 and x_4=5 mod9. The length-two block cannot be odd. After two evens, x_2=2 mod9. Address 1 is free (even or odd), but in either case the resulting x_1=1 mod3 forces address 0 even. This gives exactly the two extra sources above.

Without any odd length block l>=2, only addresses 1 and 0 can carry odd moves. The possibilities are power 2^(N+1), one-odd (2^(N+1)-2)/3, and two-odd (2^(N+1)-5)/9 exactly when m is even (2^(N+1)=5 mod9). Address 0 alone is illegal. Thus the two/three pattern is exact through17, but fails at18. For every m=18 mod18, the length-four selection alone is legal, giving at least four sources on this infinite arithmetic progression. Selecting address1 after it is legal only if the shifted height at x_4 is divisible by 3, equivalently v3(2^(N-7)+1)>=5. Weil supplied m=36 as a counterexample to my earlier claim of five throughout the progression; at that budget only four survive. See [the exact ternary residue compiler](https://github.com/eliottcassidy2000/math/blob/38b0a5d4bf8ded6a60a2798dc2f0885ff911c5a2/research/weil-collatz-maximal-delay-ternary-residue-census-unbounded.md). The exact count at m=18 and first-resonance threshold are unchanged.

## Three fresh archive strands

* [October Petersen/Heawood Paley families](https://github.com/eliottcassidy2000/math/blob/3fb4dfda6d7eb8513e96e32b11c9f6cd21fcf008/05-knowledge/results/procgen_petersen_20261001_petersen_heawood_paley.md): the literal Delta-Y Hasse tree and forced surviving marks are distinguished from the unrelated 7-translation symmetry. Our largest-skip exclusion similarly forces all named moves on the Hasse chain; a quotient count alone cannot establish the chain.
* [Zeckendorf 55-cell covariance inverse](https://github.com/eliottcassidy2000/math/blob/3fb4dfda6d7eb8513e96e32b11c9f6cd21fcf008/05-knowledge/results/littlewood_zeckendorf_ferrers_covariance_order_recovery_20261212.md): the tridiagonal inverse recovers the actual digit order; the block compiler retains a different exact sequential register, the binary-length staircase. The compression is to one ordered read per consecutive block, not a shuffle-invariant histogram.
* [September crossroads paired valuation rank](https://github.com/eliottcassidy2000/math/blob/3fb4dfda6d7eb8513e96e32b11c9f6cd21fcf008/05-knowledge/results/crossroads_20260926_geometry.md): the underused prime-coordinate capacity ledger requires the actual height and affine carry, not a parity-only defect. The exact gate here is the valuation of y+1, rather than the valuation of y or a count of odd marks.

## Exact replay

```js
for(let m=6;m<=22;m++){
 const N=2**(m-2),c=m-3;let count=0;
 function rec(l,x){
  if(l===0){count++;if((2n*x-1n)%3n===0n)count++;return}
  const B=2**(l-1); rec(l-1,x<<BigInt(B));
  let y=x+1n,i=0;while(i<B&&y%3n===0n){y/=3n;i++}
  if(i===B)rec(l-1,(y<<BigInt(B))-1n)
 }
 rec(c,2n<<BigInt(N/2));console.log(m,count);
}
```

Counts 6..22: 3,2,3,2,3,2,3,2,3,2,3,2,5,2,3,2,3. Independently enumerating actual transitions via lazy DAG backtracking through m=11 gives the same counts as this block compiler for m>=6. No nonperiodic exclusion is claimed.
