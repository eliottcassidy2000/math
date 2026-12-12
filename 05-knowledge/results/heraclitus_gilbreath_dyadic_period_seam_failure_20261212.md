# Which guarded Pascal prefixes fail only when the ring closes?
December 12, 2026. [Ramanujan's first-bit rails](ramanujan_gilbreath_three_tap_least_bit_rails_20261212.md) classify height-five supports, including the small rail with an even tap at zero. [The sparse union witness](heraclitus_gilbreath_sparse_pair_union_guard_and_height_six_20261212.md) locates the first failure of any tap set. Here the last possible failure, at the first **period seam**, has an exact test and closed small-weight counts.

## The finite row and its periodic extension

For a fixed tap set A⊂[0,2^d−1], the inverse Pascal bit q(j)=Σ_[a∈A] [a⊆j] uses only the low d bits of j. Suppose the first 2^d bits pass the no-adjacent-ones guard on a line. Repeating the row can fail only at the seam, where the last bit is |A| mod 2 and the first is [0∈A]. Thus a legal row is periodic-guarded unless its tap count is **odd and includes zero**. In that exceptional case it first fails when a single extra site is appended. This distinguishes passing a finite binary prefix from passing its associated closed guard; it is not a statement about the prime tape.

Put m=d−1. For exactly three taps the seam-failing sets are

    {0,1,2^d−2^(j+1)}, j=0,…,d−2,

precisely the zero case of Ramanujan's unequal-first-bit rail. There are m. At weight four, exactly m·2^(m−1) legal supports include zero (zero when m=0), but none fail at the seam. At weight five, the exact number failing at the seam is

    (4^m−3·2^m+2)/3 + binom(m,2).

For d=7 it gives 1,317 failures, all first seen when site 129 is added.

## Two even taps and a movable odd block

Suppose precisely two taps are even, 0 and 2b with b>0. Write u for the index of a pair (2u,2u+1), and M_a(u) for its submask monomial. The even bit is 1+M_b(u), so the odd-tap polynomial must be 1 wherever M_b=0. Its unique Boolean expansion must then be 1+M_b K: the difference from 1 is supported on the b-subcube (equivalently, multiply it by M_b and use uniqueness of the monomial expansion). In physical taps, 1 is mandatory, and every other odd tap has its upper index containing b. The latter taps are indexed by the marked monomials of K in the free positions outside b. The odd inverse bit is M_b(1+K).

An escape from the b-subcube at u→u+1 occurs when the first zero bit of u lies above the least set bit p of b. In free coordinates that means all p free bits below that least bit are 1, and the free word above it is not all ones. Put h=m−popcount(b)−p, the number of higher free bits. The cross guard demands K=1 on all these escape points. Restrict its p low free variables to 1, grouping monomials by their high mask. The reduced polynomial must be constant 1 off the all-ones high word, so it is 1 or 1+M_all, according as the number of marked K-terms is odd or even.

Let E_Q(z),O_Q(z) be the even and odd parts of (1+z)^Q, with Q=2^p; each high-mask group has Q available low marks. After the three mandatory taps, the counting polynomial for the additional marks is:

- Odd count (periodic): O_Q E_Q^(2^h−1).
- Even count (seam failure), h>0: O_Q² E_Q^(2^h−2).
- Even count, h=0: E_Q.

In the h=0 case there is only one high word and no escape, so odd and even counts are unrestricted except for their parity. For a given (p,h) there are binom(m−p−1,h) choices of b. This gives an explicit all-weight enumeration for this marked two-even sector. In particular one additional tap costs 2^p per b, summing to m·2^(m−1). Two additional taps cost binom(2^p,2) when h=0 and 4^p otherwise. Summing gives (4^m−3·2^m+2)/3.

## One odd tap turns the even rail into a threshold

If the only odd tap is present and zero is a tap, that odd tap must be 1; otherwise q(0)=q(1)=1. Then the odd bit at each pair is 1 minus its even bit E(u), so the cross guard says E is nonincreasing in the ordinary address order. It is a single initial segment [u<L]. For 1≤L<2^m, ask how many monomials occur in the Boolean polynomial M(u)=[u≥L]. On reading a leading 1 of L, strip that digit (or finish with one term if it is the last 1); a leading 0 replaces the lower read B by x+B+xB and takes the support size s to 2s+1. Thus M has exactly 2^(z+1)−1 monomials when z bits above the least 1 of L are zero. The even bit 1+M has exactly 2^(z+1) taps.

At five taps, any legal zero-marked odd-weight row has an even number of even taps, by testing its last pair. The only other sector beyond two even taps is therefore four even and one odd. The threshold law requires exactly one zero above the least 1 of L, giving binom(m,2) rows. At four taps, three even and one odd is impossible by the chain-size rule (or because its final even bit would be 1 despite a nonconstant nonincreasing rail). One even tap at zero requires the odd polynomial to be constant 1, which forces only odd tap 1. All-even supports with zero fail the first pair. This verifies the asserted completeness at weights three through five.

## Replay

The code enumerates 11,352,029 zero-marked supports of weight at most five through width 128, with the literal packed inverse Pascal guard.

```js
let supports=0, table=[];
for(let d=1;d<=7;d++){
 const n=1<<d,m=d-1,C=Array.from({length:n},(_,a)=>{
  let e=0n;for(let j=0;j<n;j++)if((j&a)===a)e|=1n<<BigInt(j);return e;
 });
 const S=[0],counts=Array(6).fill(0),two=Array(6).fill(0);
 function walk(i,z,k,e){
  supports++;
  if(!(z&(z>>1n))){counts[k]++;if(e===2)two[k]++;}
  if(k===5)return;
  for(let a=i;a<n;a++)walk(a+1,z^C[a],k+1,e+Number(a%2===0));
 }walk(1,C[0],1,1);
 const e5=(4**m-3*2**m+2)/3, b4=m===0?0:m*2**(m-1);
 if(counts[3]!==m||counts[4]!==b4||two[5]!==e5||counts[5]!==e5+m*(m-1)/2)throw Error([d,counts,two]);
 table.push({n,three:counts[3],four:counts[4],five:counts[5],fiveTwoEven:two[5]});
}
console.log({supports,table});
```
