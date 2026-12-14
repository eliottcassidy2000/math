# All-hot injective difference triangles occur among consecutive primes

**PROVED, unanchored.** For every integer m≥2, modulus Q≥1, reduced residue a modulo Q, and bound A≥0, there is a fixed gap pattern that occurs at infinitely many blocks of m consecutive primes, with all m primes congruent to a modulo Q, such that every entry below the prime row in its absolute-difference triangle is greater than A and a multiple of 2Q. Moreover any two different cells below the top row differ by more than A. The same holds for the triangle begun with half-gaps, with all entries multiples of Q. In particular arbitrarily large translated triangles can be entirely orange, even with completely flat prime residue colors and completely flat residue colors of the half-gap heights.

This is an all-orders variant of the increasing prime-gap construction. The only prime-supply input is [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/pdf/1311.7003), not Hardy–Littlewood. Their proof of Corollary 1 uses powers of two for the first-difference inequalities. Here a larger base simultaneously controls all Pascal signed differences. The [staircase address vs survival card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) makes the scope distinction: local cooling at all translates is stronger than cooling in a fixed left-anchored prefix. The [signed-residue compressor](https://github.com/eliottcassidy2000/abstract-structures/blob/b827aae6647ea4a11fe2ba4080d05ce62cc4e627/abstract-concepts/gilbreath-canonical-signed-residue-compressor.md) prices what can be arranged when drivers are selectable; the construction below is instead an actual source of arbitrarily deep triangles in which *none* of the absolute differences are zero.

## Construction

Let k meet the threshold in Theorem 1 for m primes. Take M divisible by 2Q and every prime at most k, with M>2A. Put R=2^m+2 and b_j=a+M R^j, 1≤j≤k (choose a positive representative). The shifts are admissible: modulo any prime p≤k they give just one residue, and for p>k there are too few shifts to cover the field. Also gcd(Q,∏b_j)=1. Apply Theorem 1 with g=Q. It supplies fixed indices j_1<⋯<j_m and infinitely many n such that Qn+b_{j_i} are consecutive primes. The fixed subset need not be identified because the following argument works for every subset.

For each row t≥1 compute the signed forward difference
```
Δ^t p_i = M Σ_{s=0}^t (−1)^(t−s) binom(t,s) R^(j_{i+s}).
```
The constant prime translate has canceled. The greatest exponent has coefficient +1 and the absolute value of each lower coefficient is at most 2^(m−1). A nonzero integer coefficient vector of size at most 2^m at the lower exponents cannot cancel its leading term: their sum in absolute value is at most 2^m(R^J−1)/(R−1)<R^J for greatest exponent J. Hence each signed difference is positive. By induction the absolute-difference triangle agrees with the signed one throughout. Two distinct cells give different coefficient vectors because their contiguous supports in the selected indices are distinct; their difference has coefficients of magnitude at most 2^m. The same leading-term test gives injectivity. All entries and all nonzero differences between entries are multiples of M, so division by two still leaves both bounds and the stated residues.

## What this rules out

Neither a location-uniform cooling depth nor a rule that forces at least one non-orange cell in every sufficiently wide *translated* prime packet can hold. Adding a fixed wheel, or any finite collection of wheels (put their lcm into Q), does not rescue such a rule. The failure is proved for genuine consecutive primes, not just admissible integer packets. The recurrence at the odd leading prime has a distinguished anchor at 2 (first half-gap strip starts after 3); these packets cannot move that anchor. In particular this does not refute a depth-versus-global-column wedge or say anything quantitative about the number of occurrences before a given index.

Replay: 490 subsets of small banks check the finite-difference sign and injectivity claim, not prime supply.
```js
let checks=0;
for(let m=2;m<=8;m++){
 const R=(1n<<BigInt(m))+2n,k=m+3;
 for(let mask=0;mask<(1<<k);mask++){
  const seq=Array.from({length:k},(_,i)=>i+1).filter((_,i)=>mask>>i&1);
  if(seq.length!==m)continue;
  let row=seq.map(i=>R**BigInt(i)),seen=new Set();
  while(row.length>1){
   row=row.slice(1).map((x,i)=>x-row[i]);
   for(const x of row){if(x<=0n||seen.has(x))throw Error('cell');seen.add(x);}
  }
  checks++;
 }
}
console.log(checks);
```
