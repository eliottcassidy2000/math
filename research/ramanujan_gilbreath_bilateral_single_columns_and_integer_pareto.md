# Bilateral single-edge Pascal columns are indexed by the set bits of the length

A binary top word of length n has a left XOR edge and a right XOR edge (the left edge computed from the reversed top word). Call the pair **single-edge** when each edge has exactly one 1. The [odd-total classification](https://github.com/eliottcassidy2000/math/blob/27fb699241c80187cfc156ebb2af01a8bbdba404/research/gilbreath_pareto_rib_budget_and_all_length_equality_20261214.md) determines such words with odd total weight. Dropping that restriction has an exact, short rule:

> For every set bit r of n, let h=n mod 2^r. There is one word, with support {i<n : i contains h bitwise}. These are all, and every word is palindromic (the two unique edge addresses are both h). There are popcount(n) words. Exactly v₂(n+1) have odd total weight.

For instance n=13 gives addresses 0,1,5; only address 0 has odd total weight. Earlier length-13 toll addresses refer to a different test: here h indexes a one-hot Pascal edge of the parity tape, not an integer second toll in a prescribed positive gap model.

## The even branch decimates

The binary Pascal matrix is its own inverse, so a left unit edge at h means exactly the indicated Lucas column. For an odd-weight column whose reversal is also a Lucas column, the cited odd classification says n is odd and the unit addresses are h=h'=b−1 for powers of two b with 2b|n+1. These give exactly the truncations at the trailing one bits of n, and v₂(n+1) choices. (At even n odd equality is impossible by the rectangular budget theorem.) We now only need to classify even weight.

An even column has at least two support sites. Write b for the first power of two missing from h. The first gap in its sorted support equals b. Every gap has 2-adic valuation log₂ b: in the increasing sums of free bit weights, the smallest free bit changes at every step and all others are larger. Apply the same fact to the reversed column, so the first free bit of h' is also b. Every support site is congruent to b−1 modulo b, and reflection requires n≡−1 mod b. Write D=(n+1)/b−1 and reduce coordinates i=bq+b−1. The admissible q are 0,…,D−1. In q-coordinates, h and h' both have least significant bit free, so a column consists of aligned even/odd pairs, possibly with a trailing singleton if D is odd. The weight is even, so no singleton occurs. If D were odd, reflection would send the last occupied odd coordinate to an odd coordinate, whereas a Lucas column with bit 0 free starts at an even coordinate. Therefore D is even.

It follows that b is forced to be 2^v₂(n+1). Collapse each aligned pair in q to one site: the two reflected columns become the exact same problem at shorter length d=D/2, with left address (h−(b−1))/(2b) and right address (h'−(b−1))/(2b). Conversely pair-lifting any bilateral one-hot word of length d gives an even-weight one at n. If d=0 there are none. Passing from n to d removes the trailing one bits of n and the zero immediately above them (or stops at d=0). The inverse lift restores exactly those low bits in the read address. Combined with the odd branch this proves that every set bit of n gives exactly its low-bit truncation as claimed.

## Exact integer budgets: the positive starting gaps cost one each

For a positive integer divided-gap word x of length n, write v=x mod 2 and let L(v),R(v) be the binary edge words. The numerical left toll is the sum of the full absolute-difference edge, including its positive initial gap. Among positive integer words with this prescribed parity v, the least numerical tolls on both sides are achieved simultaneously by the top word 1 when v_i=1 and 2 otherwise. In all later rows it is binary, so the least tolls are
```
(wt L(v) + 2(1−v₀), wt R(v) + 2(1−v_(n−1)))
 = (1+wt L(1+v), 1+wt R(1+v)).
```
The lower bound for arbitrary x follows termwise from parity and positivity. Complementing v changes only depth-zero edge bits.

If n is even and the divided gaps have odd total parity, the complemented word still has odd total parity. Thus the exact numerical budget staircase for integer thresholds A,B≥2 is
```
floor(log₂(A−1)) + floor(log₂(B−1)) ≥ v₂(n).
```
The Pareto corners are (1+2^j,1+2^(v₂(n)−j)). This extends the previously weighted positive-start analysis to rectangular budgets at arbitrary even lengths.

If n≥3 is odd and the divided gaps have odd total parity, constant all-one gaps have toll pair (1,1). Among **nonconstant positive integer tapes**, both sides have a simultaneously attainable minimum: **(2,2) when n is not 2^k−1, and (3,3) when it is**. For a complemented, nonzero even-weight tape, (2,2) is exactly the even one-hot classification above. At length 2^k−1 every Lucas column has odd weight (delete the last site from a full dyadic cube), so every nonzero even tape has each edge weight at least two. XOR two of the odd palindromic bilateral unit columns to attain (3,3). If the parity tape is instead constant all-one but the integer tape is not constant, each side pays at least three: either its initial odd gap is ≥3 or the first deviation from a string of initial ones produces an even positive charge at its first possible depth. This also prevents the constant parity from slipping under the claimed floors.

These are exact consequences at the two named ribs, not lower bounds on an arbitrary bypass or claims that the integer optimizers occur on actual primes. The sharp constant (1,1) on a sufficiently long marked prime run is already excluded by the [missing-prime progression test](https://github.com/eliottcassidy2000/math/blob/aecfb2835a7f7774a010171f5942eafa83b36af6/research/gilbreath_hot_rib_two_toll_prime_bound_20261214.md). The odd-length binary-address law is a new, separate post-exclusion threshold.

## Replay

The check tests 131,328 Lucas columns through length 512 and 21,837 positive binary-height tapes with odd sum and n odd up to 15.
```js
const out=(()=>{
const support=(n,h)=>Array.from({length:n},(_,i)=>i).filter(i=>(i&h)===h);
const pop=n=>{let s=0;for(;n;n&=n-1)s++;return s;};
let comparisons=0;
for(let n=1;n<=512;n++){
 const observed=[];
 for(let h=0;h<n;h++){
  const s=support(n,h),g=n-1-s.at(-1),t=support(n,g);comparisons++;
  if(s.length===t.length&&s.every((x,i)=>n-1-x===t.at(-1-i))){
   if(h!==g)throw Error('asymmetry');
   observed.push(h);
  }
 }
 const expected=[];for(let p=1;p<=n;p*=2)if(n&p)expected.push(n%p);
 if(observed.join()!==expected.join()||observed.length!==pop(n))throw Error('wrong indices');
}
function costs(w){
 let l=0,r=0;
 while(w.length){l+=w[0];r+=w.at(-1);w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));}
 return [l,r];
}
let integral=0;
for(let n=3;n<=15;n+=2){
 let seen=false,expected=(n&(n+1))?2:3;
 for(let w=1;w<(1<<n)-1;w++){
  const x=Array.from({length:n},(_,i)=>(w>>i&1)?1:2);
  if(!(x.reduce((a,b)=>a+b,0)&1))continue;integral++;
  const [l,r]=costs(x);if(l<expected||r<expected)throw Error('lower');
  if(l===expected&&r===expected)seen=true;
 }
 if(!seen)throw Error('not sharp');
}
return {comparisons,integral};

})();
if(out.comparisons!==131328||out.integral!==21837)throw Error('unexpected');
```

## A one-sided actual-prime exclusion from the length's trailing ones

There is also a prime obstruction that does **not** assume the other rib is cheap. Let n be odd, let g=v₂(n+1), and assume the divided gaps have odd sum and are not constant. If one numerical staying toll is at most two, its initial gap must be 1: an initial 2 leaves only zero future charges, which by the leading-edge triangular recurrence forces the whole tape constant. The next and only charge is then 1 at some depth h>0. The complemented parity tape has even weight, and its edge on this side is a single one at h. Hence it is the truncated Lucas column at h.

For h<2^g−1, its support has **odd** cardinality. Partition the indices into blocks of size 2^g: each full block has an even number of Lucas sites, since a low bit is free, and the last block is full except for its final all-one index. Removing that index makes the count odd. Thus h≥2^g−1. If n is not all ones in binary, the address h=2^g−1 itself has even nonzero support, with (n+1)/2^g−1 sites. So this lower bound on the *first possible unit charge* is exact even for a single side; at all-ones length, no address works at all.

All gaps before h on the chosen side are 1, since the first deviation from a preceding constant word shows up at its own depth on that edge. Therefore on a marked prime run modulo 2m, if an odd prime ℓ∤m satisfies ℓ≤2^g and all the named primes exceed ℓ, this low toll is impossible on **either** side separately. The h consecutive gaps of size m would supply ℓ primes in an arithmetic progression of step 2m and hit a multiple of ℓ. This applies without a two-height assumption, but still requires odd total divided parity, odd number of inside gaps, and a nonconstant run. It does not turn a local staying-toll bound into a wall intersection theorem.
